"""Use the generation adapter's chemistry for atom-level review and sampling."""
from pathlib import Path
import sys

from rdkit import Chem

generation = str(Path(__file__).resolve().parents[2] / '01_molecule_generation')
if generation not in sys.path:
    sys.path.insert(0, generation)

from src.adapters.reinvent4 import validate_scaffold
from src.cores import _boundary_bonds, _core_atom_indices, derive_design_core


def mapped_seed(molecule):
    result = Chem.Mol(molecule)
    for atom in result.GetAtoms():
        atom.SetAtomMapNum(atom.GetIdx() + 1)
    return result


def sampling_core(molecule, indices, seed_id):
    core = derive_design_core(molecule, indices, seed_id=seed_id, max_attachment_points=1)
    scaffold = Chem.MolFromSmiles(core.design_core)
    for atom in scaffold.GetAtoms():
        if atom.GetAtomicNum():
            atom.SetAtomMapNum(0)
    smiles = Chem.MolToSmiles(scaffold, isomericSmiles=True)
    validate_scaffold(smiles)
    return core, smiles


def preview(molecule, indices, seed_id):
    result = {'seed_id': seed_id, 'valid': False, 'retained': [], 'boundary': []}
    if not isinstance(indices, list) or not indices or any(
        type(i) is not int or not 1 <= i <= molecule.GetNumAtoms() for i in indices
    ):
        return {**result, 'reason': 'Select valid core atoms'}
    keys = sorted(set(indices))
    try:
        keep = _core_atom_indices(molecule, keys)
        result['retained'] = sorted(i + 1 for i in keep)
        for bond in _boundary_bonds(molecule, keep):
            a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            inside, outside = (a, b) if a in keep else (b, a)
            result['boundary'].append({'inside': inside + 1, 'outside': outside + 1, 'bond': str(bond.GetBondType())})
        _, scaffold = sampling_core(molecule, keys, seed_id)
    except ValueError as exc:
        return {**result, 'reason': str(exc)}
    return {**result, 'valid': True, 'scaffold': scaffold, 'indices': keys}


def suggestions(molecule, seed_id):
    """Offer editable ring-containing fragments separated by one original bond."""
    try:
        framework = _core_atom_indices(molecule, [])
    except ValueError as exc:
        return [], str(exc)
    choices = set()
    for bond in molecule.GetBonds():
        if bond.IsInRing():
            continue
        fragments = Chem.GetMolFrags(Chem.FragmentOnBonds(molecule, [bond.GetIdx()], addDummies=False))
        if len(fragments) != 2:
            continue
        for fragment in fragments:
            if framework.issubset(fragment):
                choices.add(tuple(sorted(i + 1 for i in fragment)))
    options = []
    for indices in sorted(choices, key=lambda group: (len(group), group)):
        option = preview(molecule, list(indices), seed_id)
        if option['valid']:
            options.append(option)
            if len(options) == 3:
                break
    return options, '' if options else 'No single attachment bond leaves the required ring/linker framework intact.'
