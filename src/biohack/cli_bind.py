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
import itertools
import json
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger

from . import dock as dk
from .inputs import DATA_NOTE, require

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


def load_molecules(report: str | Path, alternatives: bool = False) -> list[Molecule]:
    """The structure the identification assigns to each spectrum.

    `identify` also records an alternative whenever both the library and the
    candidate list had something to say about a spectrum, and an earlier
    version of this docked those too, on the argument that the answer we
    submit is a spectrum rather than a structure, so a better-docking
    alternative strengthens the same answer. That argument is wrong in two
    ways and both cost marks.

    The pose is scored against the real ligand in the real pocket, so writing
    the pose of a molecule other than the one `structures.csv` names for that
    spectrum is scored against the wrong ligand. And the three-library /
    two-candidate split is a statement about where the five *answers* are
    found, so applying it to an alternative we happened to dock, rather than
    to the identity we submit, assigns the wrong pools: it put two spectra in
    the candidate column whose submitted identity is a library compound.

    So by default only the structure we actually submit for each spectrum is
    docked. `alternatives=True` restores the old behaviour for comparison.
    """
    calls = json.loads(Path(report).read_text())
    entries: list[tuple[str, str, str, float]] = []
    for c in calls:
        sid = c["spectrum_id"]
        # A guess is written into structures.csv because the brief says a
        # wrong guess there costs nothing. Docking one is a different
        # matter: it would put a molecule we do not believe in in front of a
        # protein and could take a shortlist place from one we do.
        if (c.get("source") or "").endswith("-guess"):
            continue
        smi = (c.get("smiles") or "").strip()
        if smi:
            entries.append((sid, smi, c.get("inchikey14") or smi,
                            c.get("source", "")))
        if alternatives:
            alt = (c.get("alt_smiles") or "").strip()
            if alt and alt != smi:
                entries.append((sid, alt, c.get("alt_inchikey14") or alt,
                                c.get("alt_source", "")))
    by_key: dict[str, Molecule] = {}
    for sid, smi, key, source in entries:
        m = by_key.get(key)
        if m is None:
            by_key[key] = Molecule(
                key=key,
                smiles=smi,
                spectrum_ids=[sid],
                source=source,
                score=0.0,
            )
        elif sid not in m.spectrum_ids:
            m.spectrum_ids.append(sid)
    # the score each molecule is listed with, for the screen's ordering
    best: dict[str, float] = {}
    for c in calls:
        for key, sc in (
            (c.get("inchikey14") or (c.get("smiles") or ""), c.get("score")),
            (c.get("alt_inchikey14") or (c.get("alt_smiles") or ""),
             c.get("alt_score")),
        ):
            if key:
                best[key] = max(best.get(key, 0.0), float(sc or 0.0))
    for key, m in by_key.items():
        m.score = best.get(key, 0.0)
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
    ap.add_argument("--shortlist", type=int, default=20,
                    help="library molecules per target in the careful pass")
    ap.add_argument(
        "--shortlist-candidates",
        type=int,
        default=40,
        help=(
            "candidate-list molecules per target in the careful pass, best "
            "first by the quick screen (0 = every one of them)"
        ),
    )
    ap.add_argument(
        "--no-final",
        action="store_true",
        help="run the quick screen only and stop, writing no answers",
    )
    ap.add_argument(
        "--no-screen",
        action="store_true",
        help="skip unscreened molecules and rank from the cache as it stands",
    )
    ap.add_argument(
        "--dock-alternatives",
        action="store_true",
        help=(
            "also dock the runner-up structure for each spectrum. Off by "
            "default: the pose we write has to be the molecule structures.csv "
            "names for that spectrum, or it is scored against the wrong "
            "ligand, and the library/candidate split applies to the identity "
            "we submit rather than to a variant we happened to dock"
        ),
    )
    ap.add_argument(
        "--expect-candidates",
        type=int,
        default=-1,
        help=(
            "how many of the five rank-1 answers should come from the "
            "candidate list (-1 = no constraint)"
        ),
    )
    ap.add_argument(
        "--consensus",
        action="store_true",
        help="re-score the shortlist with Vinardo and rank on both",
    )
    ap.add_argument("--max-molecules", type=int, default=0)
    ap.add_argument("-j", "--jobs", type=int, default=0)
    args = ap.parse_args(argv)

    require(args.report, "the identification report",
            note="Run `python -m biohack identify` first.")
    proteins = require(args.proteins, "the protein folder", note=DATA_NOTE)
    pockets_path = require(proteins / "pockets.csv", "pockets.csv", note=DATA_NOTE)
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

    molecules = load_molecules(args.report, alternatives=args.dock_alternatives)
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
            0 if m.source.startswith("candidate") else 1,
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
    if args.no_screen and jobs:
        print(f"skipping {len(jobs)} unscreened dockings, ranking from cache", flush=True)
        jobs = []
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

    if args.no_final:
        print("screen only; no answers written", flush=True)
        return 0

    by_smiles = {m.smiles: m for m in molecules}
    ranked: dict[str, list] = {}

    for tid in sorted(pockets):
        scored = []
        missing = 0
        for m in molecules:
            aff = affinity.get((tid, m.smiles))
            if aff is None:
                # A molecule the screen never reached cannot reach a
                # shortlist, and nothing downstream would say so: the run
                # still prints five confident answers. Say it out loud.
                missing += 1
                continue
            n_heavy = max(heavy_atoms(m.smiles), 1)
            scored.append((m, aff, aff / n_heavy))
        if missing:
            print(
                f"  [gap] target {tid}: {missing} of {len(molecules)} molecules "
                "have no screen score and cannot be ranked",
                flush=True,
            )
        if not scored:
            print(
                f"  [gap] target {tid}: nothing scored at all, so no guesses "
                "are written for it",
                flush=True,
            )
            continue
        affs = np.array([s[1] for s in scored])
        les = np.array([s[2] for s in scored])
        blend = _z(affs) + _z(les)
        # Nothing but the docking goes into this ranking: see docs/REPORT.md
        # section 2d on the family-chemotype prior we built, measured and
        # deliberately kept out of the submitted code.
        order = np.argsort(blend)
        # The candidate list has no overlap with the reference library, so a
        # spectrum that only a candidate structure explains is exactly the
        # kind of molecule the brief hid in the pile. Those always get the
        # careful second pass, whatever the quick screen made of them.
        # Ranked by the same blend as everything else, so a cap takes the
        # most promising candidates rather than an arbitrary slice.
        cands = [
            scored[i][0] for i in order if scored[i][0].source.startswith("candidate")
        ]
        if args.shortlist_candidates:
            cands = cands[: args.shortlist_candidates]
        short: list[Molecule] = list(cands)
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
        ranked[tid] = [(results[i], float(blend[i]), vinardo) for i in order]

    def write_answers(out_path: Path, poses_dir: Path) -> dict:
        """Pick and write the three guesses per target.

        Rank 1 is worth double and a wrong guess costs nothing, so which
        molecule leads each target is the decision that matters most. The
        organisers have said three of the five binders are in the reference
        library and two are in the candidate list, which turns the five
        independent choices into one assignment: pick the leaders that
        maximise total score while matching that split.
        """
        order_by_tid = {
            tid: sorted(entries, key=lambda e: e[1]) for tid, entries in ranked.items()
        }

        leaders = _choose_leaders(order_by_tid, args.expect_candidates)
        rows: list[tuple[str, str, int]] = []
        summary: dict[str, list[dict]] = {}
        for tid in sorted(order_by_tid):
            entries = order_by_tid[tid]
            lead = leaders.get(tid)
            if lead is not None:
                entries = [entries[lead]] + [
                    e for i, e in enumerate(entries) if i != lead
                ]
            entries = _three_guesses(entries)

            summary[tid] = []
            for rank, ((mol, aff, pose), _blend, vin) in enumerate(entries[:3], start=1):
                rows.append((tid, mol.best_spectrum, rank))
                summary[tid].append(
                    {
                        "rank": rank,
                        "spectrum_id": mol.best_spectrum,
                        "smiles": mol.smiles,
                        "affinity": round(aff, 2),
                        "vinardo": (
                            round(vin[mol.smiles], 2) if mol.smiles in vin else None
                        ),
                        "source": mol.source,
                    }
                )
                if rank == 1 and pose:
                    dk.pose_to_sdf(
                        pose, mol.smiles, poses_dir / f"target_{tid}.sdf"
                    )
            print(f"target {tid}: {summary[tid]}", flush=True)

        out_path.parent.mkdir(parents=True, exist_ok=True)
        with open(out_path, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["target_id", "spectrum_id", "rank"])
            for row in rows:
                w.writerow(row)
        print(f"wrote {out_path}")
        return summary

    out = Path(args.out)
    summary = write_answers(out, Path(args.poses))
    Path("outputs").mkdir(exist_ok=True)
    Path("outputs/binders.json").write_text(json.dumps(summary, indent=1))
    return 0


def _three_guesses(entries: list) -> list:
    """Pick the three answers to submit for one target, leader first.

    Three guesses are allowed and a wrong one costs nothing, so spending all
    three on the same pool is a waste. Of the five hidden binders three are
    library compounds and two are only in the candidate list, so whichever
    pool leads here, the second guess goes to the *other* one and the third
    to the next best overall. Each target then hedges both possibilities
    instead of betting three times on one.

    Two ranks must also not name the same spectrum, which would spend a
    guess on an answer already given.
    """
    if not entries:
        return []

    def pool(e) -> bool:
        return e[0][0].source.startswith("candidate")

    out = [entries[0]]
    used = {entries[0][0][0].best_spectrum}

    for want_other in (True, False):
        for e in entries[1:]:
            sid = e[0][0].best_spectrum
            if sid in used:
                continue
            if want_other and pool(e) == pool(entries[0]):
                continue
            out.append(e)
            used.add(sid)
            break
        if len(out) >= 3:
            break

    # and fill any remaining slot with the next best not already named
    for e in entries[1:]:
        if len(out) >= 3:
            break
        sid = e[0][0].best_spectrum
        if sid not in used:
            out.append(e)
            used.add(sid)
    return out[:3]


def _choose_leaders(
    ranked: dict[str, list], expect_candidates: int, depth: int = 8
) -> dict[str, int]:
    """Which molecule should lead each target.

    Rank 1 is worth double and a wrong guess costs nothing, so this is the
    highest-value decision the pipeline makes, and the five choices are not
    independent of each other. Two things tie them together.

    **One molecule cannot be the answer to two proteins.** The extract holds
    several bioactive compounds and each protein has its own binder, so the
    five leaders must name five different spectra. Without that, docking's
    own bias does real damage: a large flexible molecule scores well against
    everything, and left alone it will lead three targets at once and be
    wrong for two of them.

    **Three of the five answers are in the reference library and two only in
    the candidate list**, which the organiser confirmed. That fixes how many
    leaders come from each pool.

    So rather than taking each target's best molecule, we search for the set
    of five that satisfies both constraints with the best total score. Each
    target offers its `depth` best molecules of each kind, which is a small
    enough search to solve exactly. A target with nothing of the kind asked
    of it is left alone rather than forced.
    """
    if not ranked:
        return {}
    tids = sorted(ranked)

    def options(tid: str, want_candidate: bool | None) -> list[tuple[int, float, str]]:
        out = []
        for i, (entry, blend, _v) in enumerate(ranked[tid]):
            mol = entry[0]
            if want_candidate is not None:
                if mol.source.startswith("candidate") != want_candidate:
                    continue
            out.append((i, float(blend), mol.best_spectrum))
        return out[:depth]

    def solve(wants: list[bool | None]) -> tuple[float, dict[str, int]] | None:
        """Best distinct assignment for this pool pattern, or None."""
        lists = []
        for tid, want in zip(tids, wants):
            opts = options(tid, want)
            if not opts:
                # nothing of the kind asked for: leave this target alone
                opts = options(tid, None)[:1]
                if not opts:
                    return None
            lists.append((tid, opts))
        # hardest target first, so the search fails early rather than late
        lists.sort(key=lambda t: len(t[1]))

        best: list = [None]

        def walk(k: int, used: set[str], total: float, chosen: dict[str, int]) -> None:
            if best[0] is not None and total >= best[0][0]:
                return  # every remaining blend is a cost, never a credit
            if k == len(lists):
                best[0] = (total, dict(chosen))
                return
            tid, opts = lists[k]
            for i, blend, sid in opts:
                if sid in used:
                    continue
                chosen[tid] = i
                walk(k + 1, used | {sid}, total + blend, chosen)
                del chosen[tid]

        walk(0, set(), 0.0, {})
        return best[0]

    patterns: list[list[bool | None]]
    if expect_candidates < 0:
        patterns = [[None] * len(tids)]
    else:
        patterns = []
        for combo in itertools.combinations(
            range(len(tids)), min(expect_candidates, len(tids))
        ):
            patterns.append([n in combo for n in range(len(tids))])

    best_total, best_choice = None, None
    for wants in patterns:
        got = solve(wants)
        if got is None:
            continue
        total, choice = got
        if best_total is None or total < best_total:
            best_total, best_choice = total, choice

    if best_choice is None:
        # distinctness could not be satisfied at all; fall back to each
        # target's own best rather than returning nothing
        return {tid: 0 for tid in tids}
    return best_choice


def _z(a: np.ndarray) -> np.ndarray:
    s = a.std()
    return (a - a.mean()) / s if s else np.zeros_like(a)


if __name__ == "__main__":
    raise SystemExit(main())
