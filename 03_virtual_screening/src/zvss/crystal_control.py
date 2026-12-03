"""Heavy-atom native-ligand redocking RMSD in the deposited receptor frame."""
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdMolAlign

from .chem.rdio import iter_sdf


def _heavy(mol):
    if mol is None or mol.GetNumConformers() != 1 or not mol.GetConformer().Is3D():
        raise ValueError("Crystal comparison needs one three-dimensional conformer per record")
    return Chem.RemoveHs(mol)


def assess(reference_path, poses_path):
    """CalcRMS searches symmetry mappings without superposing the mobile ligand."""
    refs = list(iter_sdf(str(reference_path), strict=True))
    if len(refs) != 1:
        raise ValueError("Expected one deposited crystal ligand in the reference SDF")
    ref = _heavy(refs[0][0])
    signature = Chem.MolToSmiles(ref, isomericSmiles=True)
    values = []
    for mol, _ in iter_sdf(str(poses_path), strict=True):
        pose = _heavy(mol)
        if Chem.MolToSmiles(pose, isomericSmiles=True) != signature:
            raise ValueError("Native ligand chemistry differs from the exported redocking pose")
        values.append(rdMolAlign.CalcRMS(pose, ref, maxMatches=1000000,
                                         symmetrizeConjugatedTerminalGroups=True))
    if not values:
        raise ValueError(f"No native-ligand poses in {Path(poses_path).name}")
    return {"unit": "angstrom", "method": "RDKit CalcRMS, heavy atoms, symmetry-aware, no alignment",
            "n": len(values), "top1_rmsd_A": values[0], "best_rmsd_A": min(values),
            "best_mode": values.index(min(values)) + 1, "mode_rmsd_A": values}
