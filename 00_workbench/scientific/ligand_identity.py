"""Validate the screened chemical state against one selected coordinate record."""
import io


class CandidateRejected(ValueError):
    """A candidate-specific scientific failure. Other candidates may proceed."""


def checked_pose(smiles, sdf):
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors
    reference = Chem.MolFromSmiles(smiles or '')
    if not smiles or reference is None or reference.GetNumAtoms() == 0:
        raise CandidateRejected('invalid_registry_smiles')
    source = io.BytesIO(sdf) if isinstance(sdf,bytes) else str(sdf)
    supplier = iter(Chem.ForwardSDMolSupplier(source,removeHs=False))
    sentinel = object()
    pose = next(supplier,None)
    if pose is None or next(supplier,sentinel) is not sentinel:
        raise CandidateRejected('invalid_sdf: exactly one readable pose required')
    if not pose.GetNumConformers():
        raise CandidateRejected('missing_pose_coordinates')
    def clean(mol):
        mol = Chem.RemoveHs(Chem.Mol(mol))
        for atom in mol.GetAtoms():
            atom.SetAtomMapNum(0)
        return mol
    ref, obs = clean(reference), clean(pose)
    expected, actual = (Chem.MolToSmiles(m) for m in (ref,obs))
    if expected != actual:
        reasons = []
        if Chem.GetFormalCharge(ref) != Chem.GetFormalCharge(obs):
            reasons.append('formal_charge')
        if rdMolDescriptors.CalcMolFormula(ref) != rdMolDescriptors.CalcMolFormula(obs):
            reasons.append('molecular_formula')
        if sorted((a.GetAtomicNum(),a.GetIsotope()) for a in ref.GetAtoms()) != sorted((a.GetAtomicNum(),a.GetIsotope()) for a in obs.GetAtoms()):
            reasons.append('element_or_isotope')
        if not reasons:
            reasons.append('stereochemistry' if Chem.MolToSmiles(ref,False)==Chem.MolToSmiles(obs,False) else 'connectivity_or_bond_order')
        raise CandidateRejected('Screening identity and selected SDF chemistry differ ('+', '.join(reasons)+'): registry='+expected+' pose='+actual)
    return pose
