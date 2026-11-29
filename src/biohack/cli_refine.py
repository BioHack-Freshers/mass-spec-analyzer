"""Fill in the header fields the identification implies.

The figures print a precursor far more often than they print a polarity.
But once a spectrum has a structure, the polarity is arithmetic rather than
a guess: a protonated molecule is 1.0073 heavier than the neutral and a
deprotonated one is 1.0073 lighter, and no other common adduct is within a
tenth of a mass unit of either. So where the figure showed no sign and the
identification is confident, the sign can be worked out.

This is a separate stage on purpose. `extract` writes only what it read off
the picture; this stage says plainly that it is adding what follows from a
later step, and it refuses to add anything when the match is weak or when
no adduct fits the mass.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from .inputs import require
from . import fragment
from .spectra import read_mgf, write_mgf

MIN_SCORE = 0.70  # a weak match must not be allowed to invent a polarity
# Wide on purpose. Where the figure printed no precursor we take the
# heaviest peak, which carries the axis's own error of a tenth of a mass
# unit or so. That is no obstacle here: the nearest two adducts differ by
# 2.01, so a 0.3 window still tells [M+H]+ from [M-H]- without ambiguity.
TOL = 0.3

# (mass shift from the neutral, adduct, polarity)
ADDUCTS = (
    (1.007276, "[M+H]+", "positive"),
    (-1.007276, "[M-H]-", "negative"),
    (22.989218, "[M+Na]+", "positive"),
    (18.033823, "[M+NH4]+", "positive"),
    (38.963158, "[M+K]+", "negative"),
    (34.969402, "[M+Cl]-", "negative"),
)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="biohack-refine")
    ap.add_argument("--spectra", default="submission_files/spectra.mgf")
    ap.add_argument("--report", default="outputs/identification.json")
    ap.add_argument("--out", default="submission_files/spectra.mgf")
    ap.add_argument("--min-score", type=float, default=MIN_SCORE)
    args = ap.parse_args(argv)

    require(args.spectra, "the extracted spectra",
            note="Run `python -m biohack extract` first.")
    require(args.report, "the identification report",
            note="Run `python -m biohack identify` first.")

    calls = {
        c["spectrum_id"]: c
        for c in json.loads(Path(args.report).read_text())
    }

    added = {"IONMODE": 0, "CHARGE": 0, "ADDUCT": 0}
    no_adduct_fits = 0
    out = []
    for s in read_mgf(args.spectra):
        out.append(s)
        if "IONMODE" in s.meta:
            continue
        call = calls.get(s.title)
        if not call or not call.get("smiles"):
            continue
        if float(call.get("score") or 0.0) < args.min_score:
            continue
        if s.precursor is None:
            continue
        mass = fragment.exact_mass(call["smiles"])
        if mass is None:
            continue
        fits = [
            (abs(mass + shift - s.precursor), adduct, pol)
            for shift, adduct, pol in ADDUCTS
            if abs(mass + shift - s.precursor) <= TOL
        ]
        if not fits:
            no_adduct_fits += 1
            continue
        _d, adduct, pol = min(fits)
        s.meta["IONMODE"] = pol
        s.meta["CHARGE"] = "1+" if pol == "positive" else "1-"
        s.meta.setdefault("ADDUCT", adduct)
        added["IONMODE"] += 1
        added["CHARGE"] += 1
        added["ADDUCT"] += 1

    n = write_mgf(args.out, out)
    print(
        f"refined {n} spectra: added {added['IONMODE']} polarities from the "
        f"identified structure; {no_adduct_fits} had a structure whose mass "
        f"no single-charge adduct reconciles with the printed precursor",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
