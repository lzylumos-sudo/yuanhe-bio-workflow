"""Validate the screened chemical state against one selected coordinate record."""
import io
import math
from pathlib import Path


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
    if not pose.GetNumConformers() or not pose.GetConformer().Is3D() or not all(
            math.isfinite(v) for point in pose.GetConformer().GetPositions() for v in point):
        raise CandidateRejected('missing_or_invalid_3d_pose_coordinates')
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


def compare_receptors(reference, prepared):
    def atoms(path):
        heavy={};hydrogens=0;terminal={}
        for row in Path(path).read_text().splitlines():
            if not row.startswith(('ATOM  ','HETATM')):continue
            name=row[12:16].strip();element=row[76:78].strip() or name.lstrip('0123456789')[:1]
            if element in {'H','D'}:
                hydrogens+=1
                continue
            key=(row[21:22],row[22:27],row[17:20],name,row[16:17])
            if key in heavy:raise ValueError('Duplicate heavy atom in receptor identity')
            heavy[key]=tuple(float(row[i:i+8]) for i in (30,38,46))
            if row.startswith('ATOM  '):terminal[key[0]]=key[1]
        return heavy,hydrogens,terminal
    before,_,_=atoms(reference);after,hydrogens,terminal=atoms(prepared)
    extra=after.keys()-before.keys()
    if not before or not hydrogens or before.keys()-after.keys() or any(k[3]!='OXT' or terminal.get(k[0])!=k[1] for k in extra):
        raise ValueError('Prepared receptor differs beyond hydrogens and terminal OXT')
    maximum=max(math.dist(x,after[k]) for k,x in before.items())
    if not math.isfinite(maximum) or maximum>0.01:raise ValueError('Prepared receptor moved relative to the screened pose')
    return {'common_heavy_atoms':len(before),'hydrogens':hydrogens,'added_terminal_OXT':len(extra),'max_coordinate_delta_A':maximum}


def cluster_atom_order(cluster, itp, residue='LIG'):
    pdb_rows=[row for row in Path(cluster).read_text().splitlines()
              if row.startswith(('ATOM  ','HETATM')) and row[17:20].strip()==residue]
    if len({row[21:27] for row in pdb_rows})!=1:
        raise ValueError('Expected one ligand residue in cluster PDB')
    names=[row[12:16].strip() for row in pdb_rows]
    topology=[]
    section=None
    for row in Path(itp).read_text().splitlines():
        row=row.partition(';')[0].strip()
        if row.startswith('['):section=row.strip('[] ').strip()
        elif section=='atoms' and row:
            fields=row.split()
            if len(fields)<6 or not fields[0].isdigit():raise ValueError('Incomplete ligand ITP atom table')
            if fields[3]==residue:topology.append((int(fields[0]),fields[4]))
    if not names or len(set(names))!=len(names) or list(enumerate(names,1))!=topology:
        raise ValueError('Cluster PDB ligand atom order differs from ITP or atom names are ambiguous')
    return names
