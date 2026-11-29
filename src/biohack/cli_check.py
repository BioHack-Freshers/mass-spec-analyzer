"""Check the submission files before handing them in.

The three answer files are scored by someone else's parser, so a formatting
mistake costs the whole section rather than one row — and none of the bugs
this catches would show up as a crash during a run. A target with four
guesses scores zero. A pose holding a different molecule from the one
`structures.csv` names for that spectrum is scored against the wrong ligand.
Both look completely normal in the output.

So this is the last thing we run:

    python -m biohack check

It reads only the files in `submission_files/` and needs no challenge data,
which means a judge can run it on a fresh clone. Exit code 0 means every
check passed; 1 means at least one did not, and each failure is printed with
the file and the thing that is wrong.

The pose check needs RDKit. Without it that one check is skipped and says so,
rather than passing silently.
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path

from .inputs import require
from .spectra import read_mgf

MAX_GUESSES_PER_TARGET = 3  # more than this and the brief scores that target zero


class Report:
    """Collects what is wrong, so one run tells you everything rather than the first thing."""

    def __init__(self) -> None:
        self.errors: list[str] = []
        self.warnings: list[str] = []
        self.checks = 0

    def check(self, ok: bool, message: str) -> bool:
        self.checks += 1
        if not ok:
            self.errors.append(message)
        return ok

    def warn(self, message: str) -> None:
        self.warnings.append(message)


def check_spectra(path: Path, rep: Report) -> set[str]:
    """Every spectrum ID we claim to have read. Everything else keys on these."""
    spectra = list(read_mgf(path))
    titles = [s.title for s in spectra]
    rep.check(bool(titles), f"{path}: no spectra at all")

    dups = [t for t, n in Counter(titles).items() if n > 1]
    rep.check(not dups, f"{path}: {len(dups)} duplicate TITLE values, e.g. {dups[:3]}")

    empty = sum(1 for s in spectra if len(s.mz) == 0)
    if empty:
        # Not an error: a figure we honestly could not read belongs in the
        # file as an empty block rather than being quietly dropped.
        rep.warn(f"{path}: {empty} spectra have no peaks (reported empty, not hidden)")

    print(f"  {path}: {len(titles)} spectra, {len(set(titles))} distinct IDs")
    return set(titles)


def check_structures(path: Path, ids: set[str], rep: Report) -> dict[str, str]:
    """`spectrum_id, smiles, inchikey14` — exactly those columns, exactly those IDs."""
    rows = list(csv.DictReader(open(path, newline="")))
    rep.check(bool(rows), f"{path}: empty")
    if not rows:
        return {}

    want = ["spectrum_id", "smiles", "inchikey14"]
    got = list(rows[0])
    rep.check(got == want, f"{path}: columns are {got}, the brief specifies {want}")

    unknown = [r["spectrum_id"] for r in rows if r["spectrum_id"] not in ids]
    rep.check(
        not unknown,
        f"{path}: {len(unknown)} spectrum_id values are not in spectra.mgf, "
        f"e.g. {unknown[:3]}",
    )

    missing = ids - {r["spectrum_id"] for r in rows}
    rep.check(
        not missing,
        f"{path}: {len(missing)} spectra in spectra.mgf have no row here, "
        f"e.g. {sorted(missing)[:3]}",
    )

    blank = sum(1 for r in rows if not r["smiles"].strip() and not r["inchikey14"].strip())
    print(f"  {path}: {len(rows)} rows, {len(rows) - blank} with a structure, {blank} blank")
    return {r["spectrum_id"]: r["smiles"].strip() for r in rows}


def check_targets(path: Path, ids: set[str], rep: Report) -> dict[str, str]:
    """At most three guesses per protein, ranked, and no spectrum named twice."""
    rows = list(csv.DictReader(open(path, newline="")))
    rep.check(bool(rows), f"{path}: empty")
    if not rows:
        return {}

    want = ["target_id", "spectrum_id", "rank"]
    got = list(rows[0])
    rep.check(got == want, f"{path}: columns are {got}, the brief specifies {want}")

    leaders: dict[str, str] = {}
    by_target: dict[str, list[dict]] = {}
    for r in rows:
        by_target.setdefault(r["target_id"], []).append(r)

    for tid in sorted(by_target):
        group = by_target[tid]
        rep.check(
            len(group) <= MAX_GUESSES_PER_TARGET,
            f"{path}: target {tid} has {len(group)} guesses; more than "
            f"{MAX_GUESSES_PER_TARGET} scores zero for that target",
        )

        ranks = sorted(r["rank"] for r in group)
        rep.check(
            ranks == [str(i) for i in range(1, len(group) + 1)],
            f"{path}: target {tid} ranks are {ranks}, expected 1..{len(group)}",
        )

        spectra = [r["spectrum_id"] for r in group]
        rep.check(
            len(set(spectra)) == len(spectra),
            f"{path}: target {tid} names the same spectrum twice ({spectra}), "
            "which spends a guess on an answer already given",
        )

        unknown = [s for s in spectra if s not in ids]
        rep.check(
            not unknown, f"{path}: target {tid} names spectra not in spectra.mgf: {unknown}"
        )

        for r in group:
            if r["rank"] == "1":
                leaders[tid] = r["spectrum_id"]

    # One molecule cannot be the binder of two different proteins.
    lead_spectra = list(leaders.values())
    rep.check(
        len(set(lead_spectra)) == len(lead_spectra),
        f"{path}: the same spectrum leads more than one target ({lead_spectra}); "
        "each protein has its own binder",
    )

    print(f"  {path}: {len(by_target)} targets, {len(rows)} guesses, leaders {leaders}")
    return leaders


def check_poses(poses: Path, leaders: dict[str, str], smiles: dict[str, str], rep: Report) -> None:
    """A pose must be the molecule we named for that spectrum, or it is scored against the wrong ligand.

    This is the check that caught a real mistake: an earlier build docked each
    spectrum's runner-up structure as well as the one it submitted, and wrote
    whichever docked better. Two of the five poses were then a molecule
    `structures.csv` did not name for that spectrum.

    Comparing heavy-atom counts is a deliberately cheap test. It will not
    catch an isomer, but it catches a different compound, which is the
    failure that actually happened.
    """
    try:
        from rdkit import Chem, RDLogger
    except ImportError:
        rep.warn(
            "pose contents not checked: RDKit is not installed "
            "(install requirements.txt to include this check)"
        )
        return
    RDLogger.DisableLog("rdApp.*")

    for tid in sorted(leaders):
        path = poses / f"target_{tid}.sdf"
        if not path.exists():
            # Poses are optional in the brief, so a missing one is not a failure.
            rep.warn(f"{path}: no pose for target {tid} (poses are optional)")
            continue

        mols = [m for m in Chem.SDMolSupplier(str(path), removeHs=True) if m is not None]
        if not rep.check(bool(mols), f"{path}: RDKit cannot read a molecule from this file"):
            continue

        named = smiles.get(leaders[tid], "")
        if not named:
            rep.warn(f"{path}: spectrum {leaders[tid]} has no SMILES to compare against")
            continue

        ref = Chem.MolFromSmiles(named)
        if ref is None:
            rep.check(False, f"structures.csv: spectrum {leaders[tid]} has unparseable SMILES")
            continue

        got, want = mols[0].GetNumHeavyAtoms(), ref.GetNumHeavyAtoms()
        rep.check(
            got == want,
            f"{path}: pose has {got} heavy atoms but structures.csv names a "
            f"{want}-atom molecule for spectrum {leaders[tid]} — the pose is "
            "not the molecule we submitted",
        )
        print(f"  {path}: {got} heavy atoms, matches spectrum {leaders[tid]}")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        prog="biohack-check",
        description="Validate submission_files/ against the formats the brief specifies.",
    )
    ap.add_argument("--spectra", default="submission_files/spectra.mgf")
    ap.add_argument("--structures", default="submission_files/structures.csv")
    ap.add_argument("--targets", default="submission_files/targets.csv")
    ap.add_argument("--poses", default="submission_files/poses")
    args = ap.parse_args(argv)

    note = "Run `python -m biohack all` to produce the submission files."
    spectra = require(args.spectra, "the extracted spectra", note=note)
    structures = require(args.structures, "the structure calls", note=note)
    targets = require(args.targets, "the target assignments", note=note)

    rep = Report()
    print("checking submission files")
    ids = check_spectra(spectra, rep)
    smiles = check_structures(structures, ids, rep)
    leaders = check_targets(targets, ids, rep)
    check_poses(Path(args.poses), leaders, smiles, rep)

    print()
    for w in rep.warnings:
        print(f"note: {w}")
    for e in rep.errors:
        print(f"FAIL: {e}")

    if rep.errors:
        print(f"\n{len(rep.errors)} of {rep.checks} checks failed")
        return 1
    print(f"\nall {rep.checks} checks passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
