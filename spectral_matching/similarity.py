"""Power-transformed cosine, coverage, and evidence scores for mass spectra."""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
import math
from statistics import median

from .peak_alignment import (
    Pair, Peak, align_peaks, candidate_indices, mass_tolerance, validate_peaks, validate_tolerance,
)

SCREEN_WEIGHTS = (0.60, 0.20, 0.20)
FULL_WEIGHTS = (0.50, 0.30, 0.20)
COMBINED_WEIGHTS = (0.30, 0.25, 0.25, 0.15, 0.05)
MODELS = ('cosine', 'legacy_weighted', 'sqrt_cosine', 'bidirectional_coverage',
          'combined', 'combined_penalty')


def validate_weights(weights: Sequence[float], count: int = 3) -> tuple[float, ...]:
    if len(weights) != count or any(not math.isfinite(w) or w < 0 for w in weights):
        raise ValueError(f"provide {count} finite, nonnegative score weights")
    total = math.fsum(weights)
    if not math.isclose(total, 1.0, rel_tol=0.0, abs_tol=1e-10):
        raise ValueError("score weights must sum to one")
    return tuple(weight / total for weight in weights)


def validate_alpha(alpha: float) -> None:
    if not math.isfinite(alpha) or not 0 <= alpha <= 1:
        raise ValueError("intensity power alpha must be finite and between zero and one")


def model_alpha(model: str, alpha: float) -> float:
    """Set the fixed transforms needed for the historical benchmark models."""
    validate_alpha(alpha)
    if model not in MODELS:
        raise ValueError(f"unknown scoring model: {model}")
    if model in ('cosine', 'legacy_weighted'):
        return 1.0
    if model == 'sqrt_cosine':
        return 0.5
    return alpha


@dataclass(frozen=True)
class PreparedSpectrum:
    """Cached vector statistics for scoring nearby peaks against the full spectrum."""

    peaks: Sequence[Peak]
    alpha: float
    transformed: tuple[float, ...]
    scaled: tuple[float, ...]
    norm: float
    total: float
    positive_count: int


def prepare_spectrum(peaks: Sequence[Peak], alpha: float = 0.5) -> PreparedSpectrum:
    """Power-transform positive peaks and preserve exact zero intensity.

    The scaled vector differs from the transformed vector only by a positive
    factor, so scaling improves numerical stability without changing cosine or
    intensity fractions. At alpha zero, positive values become one.
    """
    validate_alpha(alpha)
    validate_peaks(peaks)
    peaks = peaks if isinstance(peaks, tuple) else tuple(peaks)
    transformed = tuple(float(intensity ** alpha) if intensity > 0 else 0.0 for _, intensity in peaks)
    largest = max(transformed, default=0.0)
    scaled = tuple(intensity / largest for intensity in transformed) if largest else transformed
    return PreparedSpectrum(peaks, alpha, transformed, scaled, math.hypot(*scaled),
                            math.fsum(scaled), sum(intensity > 0 for intensity in transformed))


def _prepared(peaks: Sequence[Peak], alpha: float, supplied: PreparedSpectrum | None) -> PreparedSpectrum:
    if supplied is None:
        return prepare_spectrum(peaks, alpha)
    if supplied.alpha != alpha or (supplied.peaks is not peaks and tuple(peaks) != supplied.peaks):
        raise ValueError("prepared spectrum differs from the supplied peaks or intensity power")
    return supplied


def _mass_contribution(error: float, tolerance: float) -> float:
    return 1.0 if tolerance == 0 else max(0.0, 1.0 - error / tolerance)


def _ratio(numerator: float, denominator: float) -> float:
    if denominator == 0:
        return 0.0
    return min(1.0, numerator / denominator)


def _percent(value: float) -> float:
    return min(100.0, value * 100)


def _validated_neighbors(reference: PreparedSpectrum, experiment: PreparedSpectrum,
                         tolerance: float, ppm: float | None,
                         neighbors: Sequence[Sequence[int]] | None) -> Sequence[Sequence[int]]:
    if neighbors is None:
        return candidate_indices(reference.peaks, experiment.peaks, tolerance, ppm=ppm)
    if len(neighbors) != len(reference.peaks):
        raise ValueError("candidate index must contain one list per reference peak")
    for i, options in enumerate(neighbors):
        mass = reference.peaks[i][0]
        width = mass_tolerance(mass, tolerance, ppm)
        if len(set(options)) != len(options) or any(
                j < 0 or j >= len(experiment.peaks) or reference.transformed[i] <= 0
                or experiment.transformed[j] <= 0 or abs(experiment.peaks[j][0] - mass) > width
                for j in options):
            raise ValueError("candidate index contains a duplicate, invalid or out-of-window peak")
    return neighbors


def _best_small_alignment(reference: PreparedSpectrum, experiment: PreparedSpectrum,
                          tolerance: float, ppm: float | None, weights: tuple[float, ...],
                          options: Sequence[Sequence[int]]) -> list[Pair]:
    """Maximise the historical nonlinear screening score for up to three peaks."""
    if not any(options):
        return []
    ref = reference.scaled
    exp = experiment.scaled
    count_reference = len(ref)
    weight_c, weight_m, weight_i = weights
    choices = []
    for i, option in enumerate(options):
        mz = reference.peaks[i][0]
        width = mass_tolerance(mz, tolerance, ppm)
        errors = [(j, abs(mz - experiment.peaks[j][0])) for j in option]
        choices.append([(j, error, _mass_contribution(error, width)) for j, error in errors])
    best_key = (-1.0, -1, 0.0)
    best: list[Pair] = []
    pairs: list[Pair] = []
    used: set[int] = set()

    def visit(i: int, dot: float, squared_norm: float, mass: float, error_total: float) -> None:
        nonlocal best, best_key
        if i == count_reference:
            count = len(pairs)
            coverage = count / count_reference
            cosine = _ratio(dot, reference.norm * math.sqrt(squared_norm))
            score = _percent(weight_c * coverage + weight_m * mass / count_reference +
                             weight_i * cosine * coverage)
            key = (score, count, -error_total)
            if key > best_key:
                best_key, best = key, pairs.copy()
            return
        visit(i + 1, dot, squared_norm, mass, error_total)
        for j, error, contribution in choices[i]:
            if j in used:
                continue
            used.add(j)
            pairs.append((i, j))
            visit(i + 1, dot + ref[i] * exp[j], squared_norm + exp[j] ** 2,
                  mass + contribution, error_total + error)
            pairs.pop()
            used.remove(j)

    visit(0, 0.0, 0.0, 0.0, 0.0)
    return best


def _stage_metrics(reference: PreparedSpectrum, experiment: PreparedSpectrum, pairs: list[Pair],
                   tolerance: float, ppm: float | None, *, detailed: bool, sparse_peaks: int) -> dict:
    ref, exp = reference.scaled, experiment.scaled
    count = len(pairs)
    ref_coverage = count / len(ref) if ref else 0.0
    exp_coverage = count / len(exp) if exp else 0.0
    errors = [experiment.peaks[j][0] - reference.peaks[i][0] for i, j in pairs]
    widths = [mass_tolerance(reference.peaks[i][0], tolerance, ppm) for i, _ in pairs]
    mass_total = math.fsum(_mass_contribution(abs(error), width) for error, width in zip(errors, widths))
    dot = math.fsum(ref[i] * exp[j] for i, j in pairs)
    cosine = _ratio(dot, reference.norm * experiment.norm)
    aligned_cosine = _ratio(dot, reference.norm * math.hypot(*(exp[j] for _, j in pairs)))
    weighted_reference = _ratio(math.fsum(ref[i] for i, _ in pairs), reference.total)
    explained = _ratio(math.fsum(exp[j] for _, j in pairs), experiment.total)
    result = {
        "matched_peaks": count,
        "coverage": ref_coverage,
        "reference_coverage": ref_coverage,
        "experimental_coverage": exp_coverage,
        "weighted_reference_coverage": weighted_reference,
        "explained_experimental_intensity": explained,
        "weighted_coverage": (weighted_reference + explained) / 2.0,
        "intensity_similarity": cosine,
        "cosine": cosine,
        "full_cosine": cosine,
        "aligned_cosine": aligned_cosine,
        "mass_alignment": _ratio(mass_total, count),
        "screening_mass_alignment": _ratio(mass_total, len(ref)),
        "reference_peaks_count": len(ref),
        "experimental_peaks_count": len(exp),
        "positive_experimental_peaks": experiment.positive_count,
        "sparse_experimental": experiment.positive_count <= sparse_peaks,
        "alpha": reference.alpha,
        "absolute_tolerance_mz": tolerance if ppm is None else None,
        "tolerance_ppm": ppm,
        "pairs": [[i, j] for i, j in pairs],
    }
    if not detailed:
        return result

    ppm_errors = []
    individual = []
    for (i, j), error, width in zip(pairs, errors, widths):
        ref_mz, exp_mz = reference.peaks[i][0], experiment.peaks[j][0]
        ppm_error = error / ref_mz * 1e6
        if math.isfinite(ppm_error):
            ppm_errors.append(ppm_error)
        else:
            ppm_error = None
        individual.append({
            "reference_index": i, "experimental_index": j,
            "reference_mz": ref_mz, "experimental_mz": exp_mz,
            "signed_error_mz": error, "absolute_error_mz": abs(error),
            "signed_error_ppm": ppm_error, "tolerance_mz": width,
        })
    result.update({
        "mean_mass_error": math.fsum(abs(error) / count for error in errors) if count else None,
        "max_mass_error": max(map(abs, errors), default=None),
        "mean_signed_mass_error": math.fsum(error / count for error in errors) if count else None,
        "median_signed_mass_error": median(errors) if count else None,
        "mean_signed_mass_error_ppm": math.fsum(error / len(ppm_errors) for error in ppm_errors) if ppm_errors else None,
        "median_signed_mass_error_ppm": median(ppm_errors) if ppm_errors else None,
        "mass_errors": individual,
    })
    return result


def _legacy_result(metrics: dict, weights: tuple[float, ...], *, screening: bool) -> dict:
    first, second, third = weights
    if screening:
        coverage = metrics["reference_coverage"]
        cosine = metrics["aligned_cosine"]
        mass = metrics["screening_mass_alignment"]
        score = _percent(first * coverage + second * mass + third * cosine * coverage)
        metrics.update(cosine=cosine, intensity_similarity=cosine, mass_alignment=mass)
    else:
        score = _percent(first * metrics["cosine"] + second * metrics["weighted_reference_coverage"]
                         + third * metrics["mass_alignment"])
    return {**metrics, "score": score}


def _align(reference: PreparedSpectrum, experiment: PreparedSpectrum, tolerance: float, ppm: float | None,
           options: Sequence[Sequence[int]] | None = None, *, tie_break_mass: bool = False) -> list[Pair]:
    return align_peaks(reference.peaks, experiment.peaks, tolerance, ppm=ppm, neighbor_indices=options,
                       reference_intensities=reference.transformed, experimental_intensities=experiment.transformed,
                       tie_break_mass=tie_break_mass)


def score_model(reference: Sequence[Peak], experiment: Sequence[Peak], tolerance: float = 0.1, *,
                ppm: float | None = None, alpha: float = 0.5, model: str = 'combined_penalty',
                weights: Sequence[float] = COMBINED_WEIGHTS, penalty_peaks: int = 5, sparse_peaks: int = 3,
                screening: bool = False, screen_weights: Sequence[float] = SCREEN_WEIGHTS,
                legacy_weights: Sequence[float] = FULL_WEIGHTS,
                neighbor_indices: Sequence[Sequence[int]] | None = None,
                prepared_reference: PreparedSpectrum | None = None,
                prepared_experiment: PreparedSpectrum | None = None, include_mass_errors: bool = True) -> dict:
    """Score an explicit model with full vector norms, except historical screening.

    Alignment maximises the one-to-one transformed intensity dot product for
    modern models. The evidence multiplier is separately reported for every
    model and applies to ranking only for the combined_penalty model.
    """
    power = model_alpha(model, alpha)
    if type(penalty_peaks) is not int or penalty_peaks < 0:
        raise ValueError("penalty peak count must be a nonnegative integer")
    if type(sparse_peaks) is not int or sparse_peaks < 1:
        raise ValueError("sparse peak threshold must be a positive integer")
    validate_tolerance(tolerance)
    if ppm is not None:
        validate_tolerance(ppm)
    ref = _prepared(reference, power, prepared_reference)
    exp = _prepared(experiment, power, prepared_experiment)
    options = _validated_neighbors(ref, exp, tolerance, ppm, neighbor_indices)
    legacy = model == 'legacy_weighted'
    if legacy and screening and len(reference) <= 3:
        pairs = _best_small_alignment(ref, exp, tolerance, ppm, validate_weights(screen_weights), options)
    else:
        pairs = _align(ref, exp, tolerance, ppm, options, tie_break_mass=model not in ('legacy_weighted', 'cosine'))
    metrics = _stage_metrics(ref, exp, pairs, tolerance, ppm, detailed=include_mass_errors, sparse_peaks=sparse_peaks)
    if legacy:
        metrics = _legacy_result(metrics, validate_weights(screen_weights if screening else legacy_weights),
                                 screening=screening)
        raw = metrics['score']
    elif model in ('cosine', 'sqrt_cosine'):
        raw = _percent(metrics['cosine'])
    elif model == 'bidirectional_coverage':
        raw = _percent((metrics['experimental_coverage'] + metrics['reference_coverage']) / 2.0)
    else:
        components = ('cosine', 'experimental_coverage', 'reference_coverage', 'mass_alignment', 'weighted_coverage')
        raw = _percent(math.fsum(weight * metrics[key] for weight, key in zip(validate_weights(weights, 5), components)))
    count = metrics['matched_peaks']
    factor = min(1.0, count / penalty_peaks) if penalty_peaks else 1.0
    adjusted = raw * factor
    return {**metrics, "model": model, "score": adjusted if model == 'combined_penalty' else raw,
            "unadjusted_score": raw, "evidence_adjusted_score": adjusted, "evidence_factor": factor}


def screen_score(reference: Sequence[Peak], experiment: Sequence[Peak],
                 tolerance: float = 0.1, weights: Sequence[float] = SCREEN_WEIGHTS, *,
                 ppm: float | None = None, alpha: float = 1.0) -> dict:
    """Keep the historical screening model available to earlier callers."""
    score_weights = validate_weights(weights)
    ref, exp = prepare_spectrum(reference, alpha), prepare_spectrum(experiment, alpha)
    options = candidate_indices(ref.peaks, exp.peaks, tolerance, ppm=ppm)
    pairs = (_best_small_alignment(ref, exp, tolerance, ppm, score_weights, options) if len(reference) <= 3
             else _align(ref, exp, tolerance, ppm, options))
    metrics = _stage_metrics(ref, exp, pairs, tolerance, ppm, detailed=True, sparse_peaks=3)
    return _legacy_result(metrics, score_weights, screening=True)


def full_score(reference: Sequence[Peak], experiment: Sequence[Peak],
               tolerance: float = 0.1, weights: Sequence[float] = FULL_WEIGHTS, *,
               ppm: float | None = None, alpha: float = 1.0) -> dict:
    """Keep the historical full-spectrum score available to earlier callers."""
    score_weights = validate_weights(weights)
    ref, exp = prepare_spectrum(reference, alpha), prepare_spectrum(experiment, alpha)
    pairs = _align(ref, exp, tolerance, ppm)
    metrics = _stage_metrics(ref, exp, pairs, tolerance, ppm, detailed=True, sparse_peaks=3)
    return _legacy_result(metrics, score_weights, screening=False)
