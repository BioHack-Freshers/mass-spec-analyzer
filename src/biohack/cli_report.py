"""Collect the run into one readable table and one accuracy report.

Nothing here is scored. It exists so a person can see what the pipeline
decided, and so the accuracy claims in the write-up can be regenerated
rather than remembered.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from .extract import extract_image
from .spectra import read_mgf

EXAMPLE = Path("submission_files/example_submission_files")


def example_accuracy() -> dict:
    """Peak recall against the worked example, which ships with its truth."""
    truth = {s.title: s for s in read_mgf(EXAMPLE / "spectra.mgf")}
    rows = []
    for p in sorted((EXAMPLE / "example_spectra").iterdir()):
        for s in extract_image(p):
            t = truth.get(s.title)
            if t is None:
                continue
            hits = sum(
                1 for m in t.mz if len(s.mz) and float(np.min(np.abs(s.mz - m))) <= 0.3
            )
            rows.append(
                {
                    "spectrum_id": s.title,
                    "true_peaks": len(t.mz),
                    "found_peaks": len(s.mz),
                    "matched": hits,
                    "recall": round(hits / len(t.mz), 3),
                }
            )
    mean = float(np.mean([r["recall"] for r in rows])) if rows else 0.0
    return {"per_spectrum": rows, "mean_recall": round(mean, 3)}


def run_summary(spectra_path: str | Path, report_path: str | Path) -> dict:
    spectra = list(read_mgf(spectra_path))
    calls = {c["spectrum_id"]: c for c in json.loads(Path(report_path).read_text())}

    n_peaks = [len(s.mz) for s in spectra]
    with_precursor = sum(1 for s in spectra if s.precursor is not None)
    with_polarity = sum(1 for s in spectra if s.polarity)
    with_ce = sum(1 for s in spectra if "COLLISION_ENERGY" in s.meta)
    with_formula = sum(1 for s in spectra if "FORMULA" in s.meta)
    empty = sum(1 for s in spectra if len(s.mz) == 0)

    sources: dict[str, int] = {}
    scores = []
    for c in calls.values():
        sources[c.get("source") or "none"] = sources.get(c.get("source") or "none", 0) + 1
        if str(c.get("source") or "").startswith("library"):
            scores.append(c.get("score") or 0.0)

    return {
        "spectra": len(spectra),
        "empty_spectra": empty,
        "peaks_total": int(np.sum(n_peaks)),
        "peaks_median": float(np.median(n_peaks)) if n_peaks else 0,
        "with_precursor": with_precursor,
        "with_polarity": with_polarity,
        "with_collision_energy": with_ce,
        "with_formula": with_formula,
        "identified": sources,
        "library_cosine_median": round(float(np.median(scores)), 3) if scores else None,
        "library_cosine_q25": round(float(np.percentile(scores, 25)), 3) if scores else None,
    }


def write_results_csv(spectra_path, report_path, out_path) -> int:
    spectra = {s.title: s for s in read_mgf(spectra_path)}
    calls = json.loads(Path(report_path).read_text())
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(
            [
                "spectrum_id", "n_peaks", "base_peak_mz", "precursor_mz", "polarity",
                "collision_energy", "formula", "smiles", "inchikey14",
                "identified_from", "confidence", "compound_name",
            ]
        )
        for c in calls:
            s = spectra.get(c["spectrum_id"])
            base = ""
            if s is not None and len(s.mz):
                base = f"{float(s.mz[int(np.argmax(s.intensity))]):.4f}"
            meta = s.meta if s is not None else {}
            w.writerow(
                [
                    c["spectrum_id"],
                    len(s.mz) if s is not None else 0,
                    base,
                    meta.get("PEPMASS", ""),
                    meta.get("IONMODE", ""),
                    meta.get("COLLISION_ENERGY", ""),
                    meta.get("FORMULA", ""),
                    c.get("smiles", ""),
                    c.get("inchikey14", ""),
                    c.get("source", ""),
                    c.get("score", ""),
                    c.get("name", ""),
                ]
            )
    return len(calls)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="biohack-report")
    ap.add_argument("--spectra", default="submission_files/spectra.mgf")
    ap.add_argument("--report", default="outputs/identification.json")
    ap.add_argument("--results", default="outputs/results.csv")
    ap.add_argument("--accuracy", default="outputs/accuracy.json")
    ap.add_argument("--skip-example", action="store_true")
    args = ap.parse_args(argv)

    # The worked example ships with its own truth, so the headline recall can
    # always be re-derived from a clean checkout. The run summary cannot: it
    # needs outputs/identification.json, which `identify` writes and git
    # ignores. Report what is available rather than refusing to run at all —
    # a judge who has only cloned the repository should still be able to
    # check our most-quoted number.
    have_run = Path(args.report).exists()
    summary = run_summary(args.spectra, args.report) if have_run else {}
    acc = {} if args.skip_example else example_accuracy()

    Path(args.accuracy).parent.mkdir(parents=True, exist_ok=True)
    Path(args.accuracy).write_text(
        json.dumps({"worked_example": acc, "run": summary}, indent=1)
    )

    if have_run:
        n = write_results_csv(args.spectra, args.report, args.results)
        print(json.dumps(summary, indent=1))
        print(f"wrote {args.results} ({n} rows) and {args.accuracy}")
    else:
        print(
            f"no run report at {args.report}, so the run summary is skipped.\n"
            "Run `python -m biohack identify` (which needs the challenge data) "
            "to produce it. The worked-example accuracy below needs nothing "
            "but this repository.",
        )
        print(f"wrote {args.accuracy}")

    if acc:
        print(f"worked-example mean peak recall: {acc['mean_recall']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
