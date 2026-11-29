"""Say how good each identification is, and show the evidence for it.

The pipeline has to put one structure per spectrum in `structures.csv`,
which hides the difference between a molecule five reference spectra agree
on and a guess that happened to clear a threshold. This stage re-derives the
evidence for every spectrum and writes it out as a table a human can audit,
with one of three verdicts:

    library-supported  one molecule explains the peaks and nothing else is
                       close, on the evidence we have
    ambiguous          something matched, but another molecule is within
                       touching distance, or the evidence is too thin to
                       separate them
    unresolved         nothing matched well enough to name

A verdict is not a probability and is not presented as one: the columns that
produced it are all in the table, so the reader can disagree.

Nothing here changes an answer. It is a report on answers already made.
"""

from __future__ import annotations

import argparse
import csv
import json
import time
from pathlib import Path

import numpy as np

from . import library, match
from .identify import by_molecule, precursor_was_printed
from .inputs import DATA_NOTE, require
from .spectra import read_mgf

# A competing molecule this close in blended score is not distinguishable by
# anything we measured, so the call is ambiguous however good it looks.
MARGIN = 0.05
THIN_COSINE = 0.60
THIN_PEAKS = 3


def _evidence_gaps(spectrum, best, competitor, margin) -> list[str]:
    gaps = []
    if len(spectrum.mz) < THIN_PEAKS:
        gaps.append(f"only {len(spectrum.mz)} peaks read")
    if spectrum.precursor is None:
        gaps.append("no precursor printed or inferred")
    elif not precursor_was_printed(spectrum):
        gaps.append("precursor inferred from the heaviest peak, not printed")
    if not (spectrum.meta.get("FORMULA") or "").strip():
        gaps.append("no molecular formula printed")
    if spectrum.polarity is None:
        gaps.append("no polarity printed")
    if best is not None and best.cosine < THIN_COSINE:
        gaps.append(f"best cosine only {best.cosine:.2f}")
    if competitor is not None and margin is not None and margin < MARGIN:
        gaps.append(f"next molecule within {margin:.3f}")
    return gaps


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="biohack-audit")
    ap.add_argument("--spectra", default="submission_files/spectra.mgf")
    ap.add_argument("--library", default="data/ms_database/library.mgf")
    ap.add_argument("--report", default="outputs/identification.json")
    ap.add_argument("--out", default="results/audit.csv")
    ap.add_argument("--summary", default="results/audit_summary.json")
    ap.add_argument("--tol", type=float, default=0.35)
    ap.add_argument("--top", type=int, default=40)
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args(argv)

    spectra_path = require(args.spectra, "the extracted spectra")
    lib_path = require(args.library, "the reference library", note=DATA_NOTE)
    called = {}
    if Path(args.report).exists():
        called = {c["spectrum_id"]: c for c in json.loads(Path(args.report).read_text())}

    t0 = time.time()
    lib = library.build(lib_path)
    print(f"library: {len(lib)} spectra ({time.time() - t0:.0f}s)", flush=True)

    queries = list(read_mgf(spectra_path))
    if args.limit:
        queries = queries[: args.limit]

    rows = []
    tally: dict[str, int] = {}
    for n, s in enumerate(queries, start=1):
        call = called.get(s.title, {})
        hits = []
        if len(s.mz):
            hits = by_molecule(
                match.search(
                    lib,
                    s,
                    tol=args.tol,
                    top=args.top,
                    formula=(s.meta.get("FORMULA") or "").strip() or None,
                    precursor_printed=precursor_was_printed(s),
                    precise=True,
                )
            )
        best = hits[0] if hits else None
        competitor = hits[1] if len(hits) > 1 else None
        margin = (best.score - competitor.score) if (best and competitor) else None

        matched = unmatched = 0
        if best is not None:
            r_mz, _r_in = lib.peaks(best.index)
            for m in s.mz:
                j = int(np.searchsorted(r_mz, m))
                near = r_mz[max(0, j - 1) : j + 1]
                if len(near) and float(np.min(np.abs(near - m))) <= args.tol:
                    matched += 1
                else:
                    unmatched += 1

        if not call.get("smiles"):
            status = "unresolved"
        elif (
            best is not None
            and best.cosine >= THIN_COSINE
            and best.shared >= 2
            and len(s.mz) >= THIN_PEAKS
            and (margin is None or margin >= MARGIN)
            and call.get("source", "").startswith("library")
        ):
            status = "library-supported"
        else:
            status = "ambiguous"
        tally[status] = tally.get(status, 0) + 1

        rows.append(
            {
                "spectrum_id": s.title,
                "status": status,
                "n_peaks": len(s.mz),
                "smiles": call.get("smiles", ""),
                "inchikey14": call.get("inchikey14", ""),
                "source": call.get("source", ""),
                "library_entry": lib.title[best.index] if best else "",
                "cosine": round(best.cosine, 4) if best else "",
                "peaks_explained": matched,
                "peaks_unexplained": unmatched,
                "peaks_within_0.01": best.tight if best else "",
                "mean_mass_error": round(best.mass_error, 4) if best else "",
                "competitor": (competitor.name if competitor else ""),
                "competitor_inchikey14": (
                    (competitor.inchikey or "")[:14] if competitor else ""
                ),
                "competitor_cosine": round(competitor.cosine, 4) if competitor else "",
                "margin": round(margin, 4) if margin is not None else "",
                "alternative_structure": call.get("alt_smiles", "")
                or call.get("runner_up_smiles", ""),
                "missing_evidence": "; ".join(
                    _evidence_gaps(s, best, competitor, margin)
                ),
            }
        )
        if n % 200 == 0 or n == len(queries):
            print(f"  {n}/{len(queries)} audited", flush=True)

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()) if rows else ["spectrum_id"])
        w.writeheader()
        w.writerows(rows)
    Path(args.summary).write_text(json.dumps(tally, indent=1))
    print(f"wrote {out}: {tally}")
    print(
        "  a verdict is a statement about the evidence, not a probability, "
        "and every column behind it is in the table"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
