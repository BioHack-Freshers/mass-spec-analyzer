"""Weighted screening and full-spectrum scores for numerical peak lists."""
from __future__ import annotations

from collections.abc import Sequence
import math

from .peak_alignment import Pair, Peak, align_peaks, candidate_indices

SCREEN_WEIGHTS = (0.60, 0.20, 0.20)
FULL_WEIGHTS = (0.50, 0.30, 0.20)


def validate_weights(weights: Sequence[float]) -> tuple[float, float, float]:
    if len(weights) != 3 or any(not math.isfinite(w) or w < 0 for w in weights):
        raise ValueError("provide three finite, nonnegative score weights")
    total = math.fsum(weights)
    if not math.isclose(total, 1.0, rel_tol=0.0, abs_tol=1e-10):
        raise ValueError("score weights must sum to one")
    return weights[0] / total, weights[1] / total, weights[2] / total


def _scaled_intensities(peaks: Sequence[Peak]) -> list[float]:
    maximum = max((intensity for _, intensity in peaks), default=0.0)
    return [intensity / maximum for _, intensity in peaks] if maximum > 0 else [0.0] * len(peaks)


def _mass_contribution(error: float, tolerance: float) -> float:
    return 1.0 if tolerance == 0 else max(0.0, 1.0 - error / tolerance)


def _ratio(numerator: float, denominator: float) -> float:
    if denominator == 0:
        return 0.0
    # All such quantities are bounded by one mathematically.
    return min(1.0, numerator / denominator)


def _percent(value: float) -> float:
    return min(100.0, value * 100)


def _stage_metrics(
    reference: Sequence[Peak], experiment: Sequence[Peak], pairs: list[Pair],
    tolerance: float, full: bool, weights: tuple[float, float, float]
) -> dict:
    ref = _scaled_intensities(reference)
    exp = _scaled_intensities(experiment)
    errors = [abs(reference[i][0] - experiment[j][0]) for i, j in pairs]
    count = len(pairs)
    ref_coverage = count / len(ref) if ref else 0.0
    exp_coverage = count / len(exp) if exp else 0.0
    mass_total = math.fsum(_mass_contribution(error, tolerance) for error in errors)
    denominator = count if full else len(ref)
    mass = _ratio(mass_total, denominator)
    dot = math.fsum(ref[i] * exp[j] for i, j in pairs)
    exp_norm = math.hypot(*exp) if full else math.hypot(*(exp[j] for _, j in pairs))
    cosine = _ratio(dot, math.hypot(*ref) * exp_norm)
    weighted_reference = _ratio(math.fsum(ref[i] for i, _ in pairs), math.fsum(ref))
    explained = _ratio(math.fsum(exp[j] for _, j in pairs), math.fsum(exp))

    weight_a, weight_b, weight_c = weights
    if full:
        score = _percent(weight_a * cosine + weight_b * weighted_reference + weight_c * mass)
    else:
        score = _percent(weight_a * ref_coverage + weight_b * mass + weight_c * cosine * ref_coverage)
    return {
        "score": score,
        "matched_peaks": count,
        "coverage": ref_coverage,
        "reference_coverage": ref_coverage,
        "experimental_coverage": exp_coverage,
        "weighted_reference_coverage": weighted_reference,
        "intensity_similarity": cosine,
        "cosine": cosine,
        "mass_alignment": mass,
        "explained_experimental_intensity": explained,
        "mean_mass_error": math.fsum(errors) / count if count else None,
        "max_mass_error": max(errors, default=None),
        "reference_peaks_count": len(ref),
        "experimental_peaks_count": len(exp),
        "pairs": [[i, j] for i, j in pairs],
    }


def _best_small_alignment(reference: Sequence[Peak], experiment: Sequence[Peak],
                          tolerance: float, weights: tuple[float, float, float]) -> list[Pair]:
    """Maximise the nonlinear screening equation for up to three peaks."""
    options = candidate_indices(reference, experiment, tolerance)
    if not any(options):
        return []
    ref = _scaled_intensities(reference)
    exp = _scaled_intensities(experiment)
    norm = math.hypot(*ref)
    count_reference = len(reference)
    weight_c, weight_m, weight_i = weights
    choices = [[(j, abs(reference[i][0] - experiment[j][0])) for j in option]
               for i, option in enumerate(options)]
    best_key = (-1.0, -1, 0.0)
    best: list[Pair] = []
    pairs: list[Pair] = []
    used: set[int] = set()

    def visit(i: int, dot: float, squared_norm: float, mass: float, error_total: float) -> None:
        nonlocal best, best_key
        if i == count_reference:
            count = len(pairs)
            coverage = count / count_reference
            cosine = _ratio(dot, norm * math.sqrt(squared_norm))
            score = _percent(weight_c * coverage + weight_m * mass / count_reference +
                             weight_i * cosine * coverage)
            key = (score, count, -error_total)
            if key > best_key:
                best_key, best = key, pairs.copy()
            return
        visit(i + 1, dot, squared_norm, mass, error_total)
        for j, error in choices[i]:
            if j not in used:
                used.add(j)
                pairs.append((i, j))
                visit(i + 1, dot + ref[i] * exp[j], squared_norm + exp[j] ** 2,
                      mass + _mass_contribution(error, tolerance), error_total + error)
                pairs.pop()
                used.remove(j)

    visit(0, 0.0, 0.0, 0.0, 0.0)
    return best


def screen_score(reference: Sequence[Peak], experiment: Sequence[Peak],
                 tolerance: float = 0.1, weights: Sequence[float] = SCREEN_WEIGHTS) -> dict:
    """Score with unmatched reference entries set to zero in the aligned vector.

    Up to three reference peaks use exact score optimisation. Larger stages
    first maximise the intensity dot product, then apply the same score formula
    to that alignment. Avoids exponential search for 5–50 peak stages.
    """
    score_weights = validate_weights(weights)
    if len(reference) <= 3:
        pairs = _best_small_alignment(reference, experiment, tolerance, score_weights)
    else:
        pairs = align_peaks(reference, experiment, tolerance)
    return _stage_metrics(reference, experiment, pairs, tolerance, False, score_weights)


def full_score(reference: Sequence[Peak], experiment: Sequence[Peak],
               tolerance: float = 0.1, weights: Sequence[float] = FULL_WEIGHTS) -> dict:
    """Score the maximum-dot alignment with full-spectrum intensity norms.

    Mass alignment averages only the matched peaks in this final score.
    """
    score_weights = validate_weights(weights)
    pairs = align_peaks(reference, experiment, tolerance)
    return _stage_metrics(reference, experiment, pairs, tolerance, True, score_weights)
