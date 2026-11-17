"""Explicit selected-sidechain rebuilding; author identity and all other heavy atoms stay fixed."""
import math

BACKBONE=frozenset(('N','CA','C','O','OXT'))
AMINO=frozenset('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())

def atom_key(atom):
    r=atom.residue
    return (r.chain.id,r.id,r.insertionCode.strip(),atom.name)

def remove_reviewed_sidechains(fixer,parameters):
    """Delete only explicitly chosen sidechain atoms so PDBFixer can rebuild them."""
    from openmm import unit
    from openmm.app import Modeller
    selectors=parameters.get('sidechain_residues',[])
    if not isinstance(selectors,list) or any(not isinstance(x,str) or not x.strip() for x in selectors):
        raise ValueError('Side-chain selection must be a list of author chain:residue identifiers')
    selectors=[x.strip() for x in selectors]
    if len(selectors)!=len(set(selectors)):raise ValueError('Duplicate side-chain residue selections')
    if not selectors:return None
    reason=parameters.get('sidechain_reason','')
    if parameters.get('allow_sidechain_rebuild') is not True or not isinstance(reason,str) or not reason.strip():
        raise ValueError('Selected side-chain rebuilding requires explicit acknowledgement and a rationale')
    residues=list(fixer.topology.residues());chosen=[]
    for selector in selectors:
        matches=[r for r in residues if r.chain.id+':'+r.id+r.insertionCode.strip()==selector]
        if len(matches)!=1:raise ValueError('Side-chain selection is missing or ambiguous: '+selector)
        r=matches[0]
        if r.name not in AMINO:raise ValueError('Only standard amino-acid sidechains may be rebuilt')
        chosen.append(r)
    positions=fixer.positions.value_in_unit(unit.angstrom)
    removed=[];atoms=[]
    for r in chosen:
        heavy=[a for a in r.atoms() if a.element and a.element.symbol!='H' and a.name not in BACKBONE]
        if not heavy:raise ValueError('Selected residue has no existing sidechain heavy atoms: '+r.id)
        for a in r.atoms():
            if a in heavy or (a.element and a.element.symbol=='H'):
                atoms.append(a)
                if a in heavy:removed.append({'key':list(atom_key(a)),'resname':r.name,'old_xyz_A':list(positions[a.index])})
    removed_set=set(atoms)
    for a,b in fixer.topology.bonds():
        if a.residue!=b.residue and (a in removed_set or b in removed_set):
            raise ValueError('Selected sidechain has a cross-residue covalent bond; explicit covalent-system preparation is required')
    record={'explicitly_allowed':True,'selectors':selectors,'reason':reason.strip(),
            'method':'PDBFixer selected-sidechain reconstruction; Amber14 hydrogen preparation',
            'scope':'exploratory_local_sidechain_model; not a recovered experimental or native conformation',
            'backbone_preserved':True,'other_original_heavy_atoms_preserved':True,'removed_heavy_atoms':removed}
    model=Modeller(fixer.topology,fixer.positions);model.delete(atoms)
    fixer.topology=model.topology;fixer.positions=model.positions
    return record

def finish_rebuild_record(record,topology,positions):
    if record is None:return None
    from openmm import unit
    xyz=positions.value_in_unit(unit.angstrom)
    atoms={atom_key(a):a for a in topology.atoms()}
    changes=[]
    for old in record['removed_heavy_atoms']:
        atom=atoms.get(tuple(old['key']))
        if atom is None or atom.residue.name!=old['resname']:raise ValueError('Rebuilt sidechain changed atom or residue identity')
        new=list(xyz[atom.index])
        changes.append({**old,'new_xyz_A':new,'displacement_A':math.dist(old['old_xyz_A'],new)})
    return {**record,'changes':changes,'rebuilt_heavy_atom_count':len(changes)}

def hydrogen_geometry(topology,positions):
    from openmm import unit
    xyz=positions.value_in_unit(unit.angstrom);bad=[];distances=[]
    for a,b in topology.bonds():
        if not (a.element and b.element):continue
        if a.element.symbol!='H' and b.element.symbol!='H':continue
        length=math.dist(xyz[a.index],xyz[b.index]);distances.append(length)
        upper=1.6 if 'S' in {a.element.symbol,b.element.symbol} else 1.3
        if not math.isfinite(length) or not .7<=length<=upper:
            bad.append({'left':list(atom_key(a)),'right':list(atom_key(b)),'distance_A':length})
    if not distances:raise ValueError('Prepared receptor has no bonded hydrogens')
    return {'passed':not bad,'bond_count':len(distances),'min_A':min(distances),'max_A':max(distances),'invalid_bonds':bad}
