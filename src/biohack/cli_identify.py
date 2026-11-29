"""Turn the extracted spectra into structure calls."""

from __future__ import annotations

import argparse
import time
from pathlib import Path

from . import library
from .inputs import DATA_NOTE, require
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
    ap.add_argument(
        "--no-guessing",
        dest="guess",
        action="store_false",
        help=(
            "leave a spectrum blank when no route is confident, instead of "
            "writing the best match available. The brief says a wrong guess "
            "costs nothing and to leave a row blank only when you genuinely "
            "have nothing, so guessing is on by default; the report marks "
            "every guess and the binder stage ignores them"
        ),
    )
    ap.add_argument(
        "--precise",
        action="store_true",
        default=True,
        help=(
            "on by default. As well as the intensity-weighted cosine, search "
            "the library for the entry that explains every peak we read, weak "
            "peaks included, to within 0.01 m/z. The cosine on its own cannot "
            "see that: a spectrum whose base peak carries the intensity scores "
            "0.99 against anything sharing that peak, which is how spectrum "
            "0001 was called 6-hydroxy-4-methylcoumarin on two shared peaks "
            "instead of the entry that explains all four to 0.0002 m/z"
        ),
    )
    ap.add_argument(
        "--no-precise",
        dest="precise",
        action="store_false",
        help="rank on the intensity-weighted cosine alone, as earlier builds did",
    )
    args = ap.parse_args(argv)

    require(args.spectra, "the extracted spectra", note="Run `python -m biohack extract` first.")
    require(args.library, "the reference spectral library", note=DATA_NOTE)
    require(args.candidates, "the candidate structures", note=DATA_NOTE)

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
                precise=args.precise,
                guess=args.guess,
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
