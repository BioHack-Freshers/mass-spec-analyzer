"""Merge Kenzo's MGF peaks with Danylo's pairs CSV into one best-guess peak list.

Per spectrum:

a. Default to Kenzo's peaks.
b. Flag Kenzo as an axis failure if
   (i)  all of his peaks are below ``AXIS_MZ_MAX`` (a collapsed m/z axis), or
   (ii) Danylo has data for the same ID and fewer than ``MIN_MATCH_FRACTION``
        of Danylo's strong peaks (``rel_intensity >= STRONG_REL``) have a Kenzo
        peak within ``MATCH_TOL`` m/z.
c. Flagged and Danylo has data -> Danylo's peaks (source=danylo).
   Flagged and no Danylo data -> no peaks, listed as unresolved.
   Kenzo with zero peaks and no Danylo data -> unresolved.
d. Danylo-only IDs -> danylo, except images Kenzo split into panels (0815 when
   0815a/b/c exist): Danylo's unsplit reading of those is skipped.
e. Intensities are normalised per spectrum so the base peak is 100.

Usage::

    uv run python -m biohack.merge_peaks --kenzo submission_files/spectra.mgf \\
        --danylo <pairs.csv> -o outputs/raw_peaks_merged.csv
"""

from __future__ import annotations

import argparse
import bisect
import csv
import json
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

# Named thresholds (also exposed as CLI options).
AXIS_MZ_MAX = 10.0
STRONG_REL = 20.0
MATCH_TOL = 1.5
MIN_MATCH_FRACTION = 0.5

COND_AXIS_COLLAPSED = "kenzo_all_peaks_below_axis_mz_max"
COND_STRONG_MISMATCH = "danylo_strong_peak_match_below_min_fraction"

Peak = tuple[float, float]  # (mz, intensity)


@dataclass
class Settings:
    axis_mz_max: float = AXIS_MZ_MAX
    strong_rel: float = STRONG_REL
    match_tol: float = MATCH_TOL
    min_match_fraction: float = MIN_MATCH_FRACTION


@dataclass
class MergeResult:
    # spectrum_id -> list of (mz, rel_intensity, source), already normalised.
    peaks: dict[str, list[tuple[float, float, str]]] = field(default_factory=dict)
    flagged: dict[str, dict] = field(default_factory=dict)
    unresolved: list[str] = field(default_factory=list)
    kenzo_ids: list[str] = field(default_factory=list)
    danylo_only_ids: list[str] = field(default_factory=list)
    danylo_skipped_stacked: list[str] = field(default_factory=list)


def read_mgf(path: Path) -> dict[str, list[Peak]]:
    """Read MGF blocks into {TITLE: [(mz, intensity), ...]}, in file order."""
    spectra: dict[str, list[Peak]] = {}
    current: list[Peak] | None = None
    title: str | None = None
    with open(path, encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line == "BEGIN IONS":
                current, title = [], None
            elif line == "END IONS":
                if title is not None and current is not None:
                    spectra.setdefault(title, []).extend(current)
                current, title = None, None
            elif current is None:
                continue
            elif line.startswith("TITLE="):
                title = line.split("=", 1)[1].strip()
            elif "=" in line and not line[0].isdigit():
                continue  # other header fields (PEPMASS, CHARGE, FORMULA, ...)
            else:
                parts = line.split()
                if len(parts) >= 2:
                    current.append((float(parts[0]), float(parts[1])))
    return spectra


def read_pairs(path: Path) -> dict[str, list[Peak]]:
    """Read Danylo's CSV (spectrum_id,mz,rel_intensity) into {id: [(mz, rel), ...]}."""
    pairs: dict[str, list[Peak]] = defaultdict(list)
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            sid = row["spectrum_id"].strip()
            pairs[sid].append((float(row["mz"]), float(row["rel_intensity"])))
    return dict(pairs)


def axis_collapsed(peaks: list[Peak], settings: Settings) -> bool:
    return bool(peaks) and all(mz < settings.axis_mz_max for mz, _ in peaks)


def strong_match_fraction(kenzo: list[Peak], danylo: list[Peak], settings: Settings) -> float | None:
    """Fraction of Danylo's strong peaks with a Kenzo peak within match_tol.

    Returns None when Danylo has no strong peaks (nothing to judge against).
    """
    strong = [mz for mz, rel in danylo if rel >= settings.strong_rel]
    if not strong:
        return None
    kenzo_mz = sorted(mz for mz, _ in kenzo)
    matched = 0
    for mz in strong:
        i = bisect.bisect_left(kenzo_mz, mz)
        candidates = [kenzo_mz[j] for j in (i - 1, i) if 0 <= j < len(kenzo_mz)]
        if any(abs(c - mz) <= settings.match_tol for c in candidates):
            matched += 1
    return matched / len(strong)


def normalise(peaks: list[Peak]) -> list[tuple[float, float]]:
    """Scale so the base peak is 100; sort by m/z; round mz to 4 dp, intensity to 2 dp."""
    if not peaks:
        return []
    base = max(rel for _, rel in peaks)
    if base <= 0:
        return []
    out = [(round(mz, 4), round(rel * 100.0 / base, 2)) for mz, rel in peaks]
    return sorted(out, key=lambda p: p[0])


def merge(kenzo: dict[str, list[Peak]], danylo: dict[str, list[Peak]],
          settings: Settings | None = None) -> MergeResult:
    settings = settings or Settings()
    result = MergeResult(kenzo_ids=list(kenzo))
    # Danylo reads stacked images as one unsplit spectrum under the bare image ID.
    # Where Kenzo split that image into panels (0815a, 0815b, ...), Danylo's reading
    # mixes the panels together, so it must not be added as an extra spectrum.
    split_images = {sid[:-1] for sid in kenzo if sid[-1:].isalpha() and sid[:-1].isdigit()}
    danylo_only = set(danylo) - set(kenzo)
    result.danylo_skipped_stacked = sorted(danylo_only & split_images)
    result.danylo_only_ids = sorted(danylo_only - split_images)

    for sid in sorted(set(kenzo) | set(result.danylo_only_ids)):
        k_peaks = kenzo.get(sid)
        d_peaks = danylo.get(sid)

        if k_peaks is None:  # Danylo-only
            chosen, source = d_peaks, "danylo"
        else:
            conditions = []
            if axis_collapsed(k_peaks, settings):
                conditions.append(COND_AXIS_COLLAPSED)
            fraction = None
            if d_peaks:
                fraction = strong_match_fraction(k_peaks, d_peaks, settings)
                if fraction is not None and fraction < settings.min_match_fraction:
                    conditions.append(COND_STRONG_MISMATCH)
            if conditions:
                result.flagged[sid] = {
                    "conditions": conditions,
                    "strong_match_fraction": None if fraction is None else round(fraction, 4),
                }
                chosen, source = (d_peaks, "danylo") if d_peaks else (None, None)
            else:
                chosen, source = k_peaks, "kenzo"

        normalised = normalise(chosen) if chosen else []
        if not normalised:
            result.unresolved.append(sid)
            continue
        result.peaks[sid] = [(mz, rel, source) for mz, rel in normalised]
    return result


def write_outputs(result: MergeResult, output: Path, settings: Settings) -> dict:
    output.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    for sid in sorted(result.peaks):
        for mz, rel, source in result.peaks[sid]:
            rows.append((sid, mz, rel, source))
    rows.sort(key=lambda r: (r[0], r[1]))
    with open(output, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["spectrum_id", "mz", "rel_intensity", "source"])
        writer.writerows(rows)

    spectra_by_source = Counter(result.peaks[sid][0][2] for sid in result.peaks)
    peaks_by_source = Counter(r[3] for r in rows)
    summary = {
        "output": str(output),
        "settings": {
            "axis_mz_max": settings.axis_mz_max,
            "strong_rel": settings.strong_rel,
            "match_tol": settings.match_tol,
            "min_match_fraction": settings.min_match_fraction,
        },
        "spectra_total_kenzo": len(result.kenzo_ids),
        "spectra_danylo_only": len(result.danylo_only_ids),
        "danylo_skipped_stacked": result.danylo_skipped_stacked,
        "spectra_by_source": dict(sorted(spectra_by_source.items())),
        "peaks_by_source": dict(sorted(peaks_by_source.items())),
        "flagged": result.flagged,
        "unresolved": sorted(result.unresolved),
    }
    summary_path = output.with_name(output.name + ".summary.json")
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    summary["summary_path"] = str(summary_path)
    return summary


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--kenzo", type=Path, required=True, help="Kenzo's MGF (submission_files/spectra.mgf)")
    p.add_argument("--danylo", type=Path, default=None, help="Danylo's pairs CSV (spectrum_id,mz,rel_intensity)")
    p.add_argument("-o", "--output", type=Path, required=True, help="output CSV (summary JSON written beside it)")
    p.add_argument("--axis-mz-max", type=float, default=AXIS_MZ_MAX,
                   help="Kenzo is flagged if all his peaks are below this m/z (default %(default)s)")
    p.add_argument("--strong-rel", type=float, default=STRONG_REL,
                   help="Danylo peaks with rel_intensity >= this are 'strong' (default %(default)s)")
    p.add_argument("--match-tol", type=float, default=MATCH_TOL,
                   help="m/z tolerance for a strong peak to count as matched (default %(default)s)")
    p.add_argument("--min-match-fraction", type=float, default=MIN_MATCH_FRACTION,
                   help="flag Kenzo if fewer than this fraction of strong Danylo peaks match (default %(default)s)")
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    settings = Settings(args.axis_mz_max, args.strong_rel, args.match_tol, args.min_match_fraction)
    kenzo = read_mgf(args.kenzo)
    danylo = read_pairs(args.danylo) if args.danylo else {}
    result = merge(kenzo, danylo, settings)
    summary = write_outputs(result, args.output, settings)

    print(f"kenzo spectra:      {summary['spectra_total_kenzo']}")
    print(f"danylo-only spectra: {summary['spectra_danylo_only']}")
    print(f"danylo stacked readings skipped: {len(summary['danylo_skipped_stacked'])}")
    print(f"spectra by source:  {summary['spectra_by_source']}")
    print(f"peaks by source:    {summary['peaks_by_source']}")
    print(f"flagged:            {len(summary['flagged'])}")
    print(f"unresolved:         {len(summary['unresolved'])} {summary['unresolved']}")
    print(f"wrote {args.output} and {summary['summary_path']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
