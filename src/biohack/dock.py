"""Docking: which molecule fits which protein, and in what pose.

The receptors come as PDB files with a pocket box in `pockets.csv`. We
strip the crystallographic water and the co-crystallised ligands but keep
catalytic metals, because for a target like peptide deformylase the metal
is the binding site.

AutoDock Vina does the search. Nothing here talks to the network: Vina and
Meeko are ordinary Python dependencies and the scoring function ships with
them.
"""

from __future__ import annotations

import csv
import os
import tempfile
from dataclasses import dataclass
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

KEEP_HETERO = {"MG", "ZN", "NI", "MN", "FE", "CA", "CO", "CU", "K", "NA"}

METAL_PDBQT_TYPE = {
    "MG": "Mg", "ZN": "Zn", "NI": "Ni", "MN": "Mn",
    "FE": "Fe", "CA": "Ca", "CO": "Co", "CU": "Cu",
    "K": "K", "NA": "Na",
}


@dataclass
class Pocket:
    target_id: str
    centre: tuple[float, float, float]
    size: tuple[float, float, float]


def read_pockets(path: str | Path) -> dict[str, Pocket]:
    out: dict[str, Pocket] = {}
    with open(path) as fh:
        for row in csv.DictReader(fh):
            tid = row["target_id"].strip()
            out[tid] = Pocket(
                target_id=tid,
                centre=(
                    float(row["centre_x"]),
                    float(row["centre_y"]),
                    float(row["centre_z"]),
                ),
                size=(float(row["size_x"]), float(row["size_y"]), float(row["size_z"])),
            )
    return out


def split_receptor(pdb: str | Path) -> tuple[str, list[tuple[str, tuple[float, float, float]]]]:
    """Protein-only PDB text, plus the metals worth keeping."""
    lines: list[str] = []
    metals: list[tuple[str, tuple[float, float, float]]] = []
    for line in Path(pdb).read_text().splitlines():
        if line.startswith("ATOM"):
            element = line[76:78].strip().upper()
            if element == "H":
                continue
            lines.append(line)
        elif line.startswith("HETATM"):
            resname = line[17:20].strip().upper()
            if resname in KEEP_HETERO:
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
                metals.append((resname, xyz))
        elif line.startswith(("TER", "END")):
            lines.append(line)
    return "\n".join(lines) + "\n", metals


def prepare_receptor(pdb: str | Path, out_pdbqt: str | Path) -> Path:
    """PDB -> PDBQT via Meeko's receptor preparation, metals appended."""
    import subprocess
    import sys

    out_pdbqt = Path(out_pdbqt)
    out_pdbqt.parent.mkdir(parents=True, exist_ok=True)
    text, metals = split_receptor(pdb)
    with tempfile.NamedTemporaryFile("w", suffix=".pdb", delete=False) as fh:
        fh.write(text)
        clean = fh.name
    stem = out_pdbqt.with_suffix("")
    cmd = [
        sys.executable,
        os.path.join(os.path.dirname(sys.executable), "mk_prepare_receptor.py"),
        "--read_pdb", clean,
        "-o", str(stem),
        "-p",
        "-a",
        "--default_altloc", "A",
    ]
    subprocess.run(cmd, check=True, capture_output=True)
    os.unlink(clean)

    if metals:
        with open(out_pdbqt, "a") as fh:
            for i, (name, (x, y, z)) in enumerate(metals, start=1):
                t = METAL_PDBQT_TYPE.get(name, name.capitalize())
                # PDBQT is fixed-width and Vina parses it by column, so the
                # fields have to land exactly: 13-16 atom name, 17 altLoc,
                # 18-20 residue name, 22 chain, 23-26 residue number, then
                # 31-38/39-46/47-54 for x/y/z. Shifting these by even one
                # character makes Vina reject the whole receptor.
                fh.write(
                    f"HETATM{90000 + i:5d} {name:<4s} {name:>3s} Z{900 + i:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00    +0.000 {t:<2s}\n"
                )
    return out_pdbqt


def ligand_pdbqt(smiles: str, seed: int = 0xC0FFEE) -> str | None:
    """3-D conformer for a SMILES, written as a flexible-ligand PDBQT."""
    from meeko import MoleculePreparation, PDBQTWriterLegacy

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) != 0:
        if AllChem.EmbedMolecule(mol, useRandomCoords=True, randomSeed=seed) != 0:
            return None
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=400)
    except Exception:
        pass
    prep = MoleculePreparation()
    setups = prep.prepare(mol)
    if not setups:
        return None
    text, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    return text if ok else None


@dataclass
class DockResult:
    smiles: str
    affinity: float  # kcal/mol, lower is better
    pose_pdbqt: str


def dock(
    receptor_pdbqt: str | Path,
    smiles: str,
    pocket: Pocket,
    exhaustiveness: int = 8,
    n_poses: int = 5,
    cpu: int = 1,
    seed: int = 42,
    scoring: str = "vina",
) -> DockResult | None:
    from vina import Vina

    lig = ligand_pdbqt(smiles)
    if lig is None:
        return None
    v = Vina(sf_name=scoring, cpu=cpu, seed=seed, verbosity=0)
    v.set_receptor(str(receptor_pdbqt))
    v.set_ligand_from_string(lig)
    v.compute_vina_maps(center=list(pocket.centre), box_size=list(pocket.size))
    v.dock(exhaustiveness=exhaustiveness, n_poses=n_poses)
    energies = v.energies(n_poses=1)
    if len(energies) == 0:
        return None
    return DockResult(
        smiles=smiles,
        affinity=float(energies[0][0]),
        pose_pdbqt=v.poses(n_poses=1),
    )


def pose_to_sdf(pose_pdbqt: str, smiles: str, out_path: str | Path) -> bool:
    """Write a docked pose as SDF, in the receptor's own frame."""
    from meeko import PDBQTMolecule, RDKitMolCreate

    try:
        pmol = PDBQTMolecule(pose_pdbqt, is_dlg=False, skip_typing=True)
        mols = RDKitMolCreate.from_pdbqt_mol(pmol)
    except Exception:
        return False
    mols = [m for m in mols if m is not None]
    if not mols:
        return False
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    writer = Chem.SDWriter(str(out_path))
    mols[0].SetProp("SMILES", smiles)
    writer.write(mols[0])
    writer.close()
    return True
