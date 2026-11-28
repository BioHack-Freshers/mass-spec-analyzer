"""Decide which spectrum holds the binder of each protein, and dock it.

Two passes. A cheap pass docks every identified molecule into all five
pockets at low exhaustiveness, which is enough to separate the molecules
that fit from the ones that cannot. A careful pass then re-docks the
shortlist properly and writes the winning pose.

Raw affinity rewards sheer size, so the shortlist is ranked on affinity and
ligand efficiency together: a small molecule that uses every atom well is a
better candidate for a natural-product binder than a big floppy one that
merely fills the box.
"""

from __future__ import annotations

import argparse
import csv
import json
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger

from . import dock as dk

RDLogger.DisableLog("rdApp.*")

_STATE: dict = {}


@dataclass
class Molecule:
    key: str  # inchikey14
    smiles: str
    spectrum_ids: list[str]
    source: str
    score: float

    @property
    def best_spectrum(self) -> str:
        return self.spectrum_ids[0]


def load_molecules(report: str | Path) -> list[Molecule]:
    calls = json.loads(Path(report).read_text())
    by_key: dict[str, Molecule] = {}
    for c in calls:
        smi = (c.get("smiles") or "").strip()
        if not smi:
            continue
        key = c.get("inchikey14") or smi
        m = by_key.get(key)
        if m is None:
            by_key[key] = Molecule(
                key=key,
                smiles=smi,
                spectrum_ids=[c["spectrum_id"]],
                source=c.get("source", ""),
                score=float(c.get("score") or 0.0),
            )
        else:
            m.spectrum_ids.append(c["spectrum_id"])
            if float(c.get("score") or 0.0) > m.score:
                m.score = float(c.get("score") or 0.0)
                m.spectrum_ids.insert(0, m.spectrum_ids.pop())
    return list(by_key.values())


def heavy_atoms(smiles: str) -> int:
    mol = Chem.MolFromSmiles(smiles)
    return mol.GetNumHeavyAtoms() if mol else 0


def _init(receptors: dict[str, str], pockets_path: str):
    _STATE["receptors"] = receptors
    _STATE["pockets"] = dk.read_pockets(pockets_path)


def _dock_one(job):
    target, smiles, exhaustiveness, want_pose, scoring = job
    try:
        res = dk.dock(
            _STATE["receptors"][target],
            smiles,
            _STATE["pockets"][target],
            exhaustiveness=exhaustiveness,
            n_poses=9 if want_pose else 3,
            cpu=1,
            scoring=scoring,
        )
    except Exception:
        return target, smiles, None, None
    if res is None:
        return target, smiles, None, None
    return target, smiles, res.affinity, (res.pose_pdbqt if want_pose else None)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="biohack-bind")
    ap.add_argument("--report", default="outputs/identification.json")
    ap.add_argument("--proteins", default="data/proteins")
    ap.add_argument("--out", default="submission_files/targets.csv")
    ap.add_argument("--poses", default="submission_files/poses")
    ap.add_argument("--work", default="cache/receptors")
    ap.add_argument("--screen-cache", default="cache/screen.jsonl")
    ap.add_argument(
        "--screen-seconds",
        type=float,
        default=0.0,
        help="stop the screen cleanly after this long and exit; re-run to continue",
    )
    ap.add_argument("--screen-exhaustiveness", type=int, default=1)
    ap.add_argument("--final-exhaustiveness", type=int, default=16)
    ap.add_argument("--shortlist", type=int, default=20)
    ap.add_argument(
        "--consensus",
        action="store_true",
        help="re-score the shortlist with Vinardo and rank on both",
    )
    ap.add_argument("--max-molecules", type=int, default=0)
    ap.add_argument("-j", "--jobs", type=int, default=0)
    args = ap.parse_args(argv)

    proteins = Path(args.proteins)
    pockets_path = proteins / "pockets.csv"
    pockets = dk.read_pockets(pockets_path)

    work = Path(args.work)
    work.mkdir(parents=True, exist_ok=True)
    receptors: dict[str, str] = {}
    for tid in sorted(pockets):
        pdbqt = work / f"target_{tid}.pdbqt"
        if not pdbqt.exists():
            dk.prepare_receptor(proteins / f"target_{tid}.pdb", pdbqt)
        receptors[tid] = str(pdbqt)
    print(f"receptors ready: {sorted(receptors)}", flush=True)

    molecules = load_molecules(args.report)
    molecules = [m for m in molecules if heavy_atoms(m.smiles) >= 6]
    if args.max_molecules:
        molecules = molecules[: args.max_molecules]
    print(f"{len(molecules)} unique identified molecules to screen", flush=True)

    # The screen is thousands of independent dockings and takes hours, so each
    # result is appended to a cache as it lands. A re-run reads the cache back
    # and only docks what is missing, which makes the long pass restartable
    # rather than all-or-nothing.
    affinity: dict[tuple[str, str], float] = {}
    done: set[tuple[str, str]] = set()
    cache_path = Path(args.screen_cache)
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    if cache_path.exists():
        with open(cache_path) as fh:
            for line in fh:
                try:
                    rec = json.loads(line)
                except ValueError:
                    continue  # a half-written final line from a killed run
                key = (rec["target"], rec["smiles"])
                done.add(key)
                if rec["affinity"] is not None:
                    affinity[key] = rec["affinity"]
        print(f"resuming: {len(done)} screen results already cached", flush=True)

    # Order matters, because the screen may be stopped before it finishes.
    #
    # Molecule-major, so every molecule is docked into all five pockets before
    # the next one starts. Target-major would spend the whole budget on target 1
    # and leave the other four with nothing.
    #
    # And most-promising-first: the 1,500 candidate structures share no entry
    # with the reference library, so a spectrum only a candidate explains is
    # exactly what the brief hid in the pile. After those, drug-sized molecules
    # (15-40 heavy atoms) ahead of the big glycosides and lipids, which fill a
    # pocket on size alone. Nothing is excluded; it is only the order.
    def _priority(m: Molecule) -> tuple:
        n_heavy = heavy_atoms(m.smiles)
        return (
            0 if m.source == "candidate" else 1,
            0 if 15 <= n_heavy <= 40 else 1,
            -m.score,
        )

    molecules.sort(key=_priority)
    jobs = [
        (tid, m.smiles, args.screen_exhaustiveness, False, "vina")
        for m in molecules
        for tid in sorted(pockets)
        if (tid, m.smiles) not in done
    ]
    total = len(jobs) + len(done)
    if jobs:
        with open(cache_path, "a") as cache:
            with ProcessPoolExecutor(
                max_workers=args.jobs or None,
                initializer=_init,
                initargs=(receptors, str(pockets_path)),
            ) as pool:
                started = time.monotonic()
                ran = 0
                for n, (tid, smi, aff, _pose) in enumerate(
                    pool.map(_dock_one, jobs, chunksize=4), start=1
                ):
                    if aff is not None:
                        affinity[(tid, smi)] = aff
                    cache.write(
                        json.dumps({"target": tid, "smiles": smi, "affinity": aff}) + "\n"
                    )
                    ran = n
                    if n % 100 == 0 or n == len(jobs):
                        cache.flush()
                        print(f"  screened {n + len(done)}/{total}", flush=True)
                    if args.screen_seconds and time.monotonic() - started > args.screen_seconds:
                        cache.flush()
                        print(
                            f"  screen budget reached at {n + len(done)}/{total}; "
                            "re-run to continue",
                            flush=True,
                        )
                        for p in pool._processes.values():
                            p.terminate()
                        return 2
                if ran < len(jobs):
                    return 2

    by_smiles = {m.smiles: m for m in molecules}
    rows: list[tuple[str, str, int]] = []
    summary: dict[str, list[dict]] = {}

    for tid in sorted(pockets):
        scored = []
        for m in molecules:
            aff = affinity.get((tid, m.smiles))
            if aff is None:
                continue
            n_heavy = max(heavy_atoms(m.smiles), 1)
            scored.append((m, aff, aff / n_heavy))
        if not scored:
            continue
        affs = np.array([s[1] for s in scored])
        les = np.array([s[2] for s in scored])
        blend = _z(affs) + _z(les)
        order = np.argsort(blend)
        # The candidate list has no overlap with the reference library, so a
        # spectrum that only a candidate structure explains is exactly the
        # kind of molecule the brief hid in the pile. Those always get the
        # careful second pass, whatever the quick screen made of them.
        short: list[Molecule] = [m for m, _a, _l in scored if m.source == "candidate"]
        seen = {m.key for m in short}
        want = args.shortlist + len(short)
        for i in order:
            if len(short) >= want:
                break
            m = scored[i][0]
            if m.key not in seen:
                short.append(m)
                seen.add(m.key)

        final_jobs = [
            (tid, m.smiles, args.final_exhaustiveness, True, "vina") for m in short
        ]
        results = []
        with ProcessPoolExecutor(
            max_workers=args.jobs or None,
            initializer=_init,
            initargs=(receptors, str(pockets_path)),
        ) as pool:
            for _t, smi, aff, pose in pool.map(_dock_one, final_jobs):
                if aff is not None:
                    results.append((by_smiles[smi], aff, pose))
        if not results:
            continue

        # A docking score is one force field's opinion, and each has its own
        # systematic tastes. Vinardo is a different scoring function over the
        # same poses, so a molecule both rank highly is a safer answer than
        # one only Vina likes. Cheap here because it only runs on the
        # shortlist: a hundred or so dockings, not eight thousand.
        vinardo: dict[str, float] = {}
        if args.consensus:
            rescore_jobs = [
                (tid, m.smiles, args.final_exhaustiveness, False, "vinardo")
                for m, _a, _p in results
            ]
            with ProcessPoolExecutor(
                max_workers=args.jobs or None,
                initializer=_init,
                initargs=(receptors, str(pockets_path)),
            ) as pool:
                for _t, smi, aff, _pose in pool.map(_dock_one, rescore_jobs):
                    if aff is not None:
                        vinardo[smi] = aff
            print(f"  target {tid}: rescored {len(vinardo)}/{len(results)}", flush=True)

        affs = np.array([r[1] for r in results])
        les = np.array([r[1] / max(heavy_atoms(r[0].smiles), 1) for r in results])
        blend = _z(affs) + _z(les)
        if vinardo:
            # Molecules Vinardo could not score keep their Vina ranking
            # rather than being penalised for the failure.
            vin = np.array(
                [vinardo.get(r[0].smiles, np.nan) for r in results], dtype=float
            )
            known = ~np.isnan(vin)
            if known.sum() >= 3:
                vz = np.zeros(len(results))
                vz[known] = _z(vin[known])
                blend = blend + vz
        order = np.argsort(blend)

        summary[tid] = []
        for rank, i in enumerate(order[:3], start=1):
            mol, aff, pose = results[i]
            rows.append((tid, mol.best_spectrum, rank))
            summary[tid].append(
                {
                    "rank": rank,
                    "spectrum_id": mol.best_spectrum,
                    "smiles": mol.smiles,
                    "affinity": round(aff, 2),
                    "vinardo": (
                        round(vinardo[mol.smiles], 2)
                        if mol.smiles in vinardo
                        else None
                    ),
                    "source": mol.source,
                }
            )
            if rank == 1 and pose:
                dk.pose_to_sdf(pose, mol.smiles, Path(args.poses) / f"target_{tid}.sdf")
        print(f"target {tid}: {summary[tid]}", flush=True)

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["target_id", "spectrum_id", "rank"])
        for row in rows:
            w.writerow(row)
    Path("outputs").mkdir(exist_ok=True)
    Path("outputs/binders.json").write_text(json.dumps(summary, indent=1))
    print(f"wrote {out}")
    return 0


def _z(a: np.ndarray) -> np.ndarray:
    s = a.std()
    return (a - a.mean()) / s if s else np.zeros_like(a)


if __name__ == "__main__":
    raise SystemExit(main())
