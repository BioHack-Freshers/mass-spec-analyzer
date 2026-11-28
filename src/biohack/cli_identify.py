"""Turn the extracted spectra into structure calls."""

from __future__ import annotations

import argparse
import time
from pathlib import Path

from . import library
from .identify import (
    CANDIDATE_ACCEPT,
    LIBRARY_ACCEPT,
    call_spectrum,
    load_candidates,
    write_report,
    write_structures,
)
from .spectra import read_mgf


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="biohack-identify")
    ap.add_argument("--spectra", default="submission_files/spectra.mgf")
    ap.add_argument("--library", default="data/ms_database/library.mgf")
    ap.add_argument("--candidates", default="data/candidates/candidates.csv")
    ap.add_argument("--out", default="submission_files/structures.csv")
    ap.add_argument("--report", default="outputs/identification.json")
    ap.add_argument("--tol", type=float, default=0.35)
    ap.add_argument("--library-accept", type=float, default=LIBRARY_ACCEPT)
    ap.add_argument("--candidate-accept", type=float, default=CANDIDATE_ACCEPT)
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args(argv)

    t0 = time.time()
    lib = library.build(args.library)
    print(f"library: {len(lib)} spectra, {len(lib.peak_mz)} peaks "
          f"({time.time() - t0:.0f}s)", flush=True)
    cands = load_candidates(args.candidates)
    print(f"candidates: {len(cands.ids)} structures", flush=True)

    calls = []
    queries = list(read_mgf(args.spectra))
    if args.limit:
        queries = queries[: args.limit]
    for i, s in enumerate(queries, start=1):
        calls.append(
            call_spectrum(
                s,
                lib,
                cands,
                tol=args.tol,
                library_accept=args.library_accept,
                candidate_accept=args.candidate_accept,
            )
        )
        if i % 100 == 0 or i == len(queries):
            named = sum(1 for c in calls if c.smiles)
            print(f"  {i}/{len(queries)} spectra, {named} identified", flush=True)

    write_structures(args.out, calls)
    write_report(args.report, calls)
    by_source: dict[str, int] = {}
    for c in calls:
        by_source[c.source or "none"] = by_source.get(c.source or "none", 0) + 1
    print(f"wrote {args.out}: {by_source}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
