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


def refine_added_atoms(topology,positions,fixed_heavy_keys,forcefield):
    """Bounded CPU minimization: freeze every unselected original heavy atom."""
    from openmm import Context,HarmonicBondForce,LocalEnergyMinimizer,Platform,VerletIntegrator,unit
    from openmm.app import NoCutoff
    system=forcefield.createSystem(topology,nonbondedMethod=NoCutoff,constraints=None,rigidWater=False,removeCMMotion=False)
    fixed=[];mobile=[]
    before=positions.value_in_unit(unit.angstrom)
    for atom in topology.atoms():
        if atom_key(atom) in fixed_heavy_keys:
            system.setParticleMass(atom.index,0);fixed.append(atom.index)
        elif atom.element and atom.element.symbol!='H':
            mobile.append(atom)
    integrator=VerletIntegrator(.001*unit.picoseconds)
    context=Context(system,integrator,Platform.getPlatformByName('CPU'))
    context.setPositions(positions)
    initial=context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    LocalEnergyMinimizer.minimize(context,tolerance=10*unit.kilojoules_per_mole/unit.nanometer,maxIterations=2000)
    state=context.getState(getPositions=True,getEnergy=True,getForces=True)
    final=state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    result=state.getPositions();after=result.value_in_unit(unit.angstrom)
    if not math.isfinite(initial) or not math.isfinite(final):raise ValueError('Added-atom refinement has nonfinite energy')
    if any(math.dist(before[i],after[i])>1e-8 for i in fixed):raise ValueError('Added-atom refinement moved a protected original atom')
    report={'method':'Amber14 CPU minimization of added/reviewed atoms and hydrogens',
            'max_iterations':2000,'tolerance_kJ_mol_nm':10,'fixed_original_heavy_atoms':len(fixed),
            'initial_energy_kJ_mol':initial,'final_energy_kJ_mol':final,
            'scope':'local preparation only; no structural or scientific validation claim',
            'mobile_heavy_atoms':[{'key':list(atom_key(a)),'before_xyz_A':list(before[a.index]),
                'after_xyz_A':list(after[a.index]),'displacement_A':math.dist(before[a.index],after[a.index])} for a in mobile]}
    movable={a.index for a in mobile}
    bonds=[]
    for force in system.getForces():
        if isinstance(force,HarmonicBondForce):
            for i in range(force.getNumBonds()):
                a,b,length,_=force.getBondParameters(i)
                if a not in movable and b not in movable:continue
                actual=math.dist(after[a],after[b]);ideal=length.value_in_unit(unit.angstrom)
                bonds.append({'indices':[a,b],'length_A':actual,'ideal_A':ideal,'passed':abs(actual-ideal)<=.2})
    report['mobile_heavy_bonds']=bonds
    radii={'C':.76,'N':.71,'O':.66,'S':1.05,'P':1.07}
    bonded={frozenset((a.index,b.index)) for a,b in topology.bonds()}
    heavy=[a for a in topology.atoms() if a.element and a.element.symbol!='H']
    close=[];seen=set()
    for a in mobile:
        for b in heavy:
            pair=frozenset((a.index,b.index))
            if a==b or pair in bonded or pair in seen:continue
            seen.add(pair)
            if a.element.symbol not in radii or b.element.symbol not in radii:
                raise ValueError('Unsupported element in added-heavy-atom proximity audit')
            threshold=1.3*(radii[a.element.symbol]+radii[b.element.symbol])
            distance=math.dist(after[a.index],after[b.index])
            if distance<threshold:close.append({'left':list(atom_key(a)),'right':list(atom_key(b)),
                'distance_A':distance,'minimum_A':threshold})
    forces=state.getForces().value_in_unit(unit.kilojoules_per_mole/unit.nanometer)
    movable_indices=[a.index for a in topology.atoms() if a.index not in fixed]
    report['maximum_mobile_force_kJ_mol_nm']=max((math.sqrt(sum(v*v for v in forces[i])) for i in movable_indices),default=0)
    report['mobile_force_rms_kJ_mol_nm']=(math.sqrt(sum(sum(v*v for v in forces[i]) for i in movable_indices)/(3*len(movable_indices))) if movable_indices else 0)
    report['mobile_force_rms_formula']='sqrt(sum(Fx^2+Fy^2+Fz^2)/(3*N_mobile_atoms)); components in kJ/mol/nm'
    report['minimizer_termination']='OpenMM does not report iterations used or termination reason; geometry gates remain independent'
    report['nonbonded_heavy_proximity']={'criterion':'nonbonded distance >= 1.3 * sum(Cordero covalent radii); coarse false-bond guard, not a steric-energy validation',
        'checked_pairs':len(seen),'close_pairs':close,'passed':not close}
    report['passed']=all(x['passed'] for x in bonds) and not close
    del context,integrator
    return result,report

def initialize_missing_template(fixer,original_heavy,parameters):
    """One deterministic installed residue template; only previously absent atoms move."""
    import hashlib
    import numpy as np
    import pdbfixer
    from pathlib import Path
    from openmm import Vec3,unit
    from openmm.app import PDBFile
    selectors=parameters.get('template_missing_residues',[])
    if not isinstance(selectors,list) or any(not isinstance(x,str) or not x.strip() for x in selectors):
        raise ValueError('Missing-sidechain template selection must be author residue identifiers')
    selectors=[x.strip() for x in selectors]
    if len(set(selectors))!=len(selectors):raise ValueError('Duplicate missing-sidechain template selection')
    if not selectors:return []
    reason=parameters.get('template_reason','')
    if not isinstance(reason,str) or not reason.strip():raise ValueError('Template initialization requires a rationale')
    positions=fixer.positions.value_in_unit(unit.nanometer);records=[]
    for selector in selectors:
        residues=[r for r in fixer.topology.residues() if r.chain.id+':'+r.id+r.insertionCode.strip()==selector]
        if len(residues)!=1:raise ValueError('Template residue missing or ambiguous: '+selector)
        residue=residues[0]
        if residue.name not in AMINO:raise ValueError('Template initialization supports standard amino acids only')
        template_file=Path(pdbfixer.__file__).resolve().parent/'templates'/(residue.name+'.pdb')
        template=PDBFile(str(template_file))
        template_positions=template.positions.value_in_unit(unit.nanometer)
        lookup={a.name:template_positions[a.index] for a in template.topology.atoms()}
        original=[a for a in residue.atoms() if atom_key(a) in original_heavy and a.name in lookup and a.element.symbol!='H']
        added=[a for a in residue.atoms() if atom_key(a) not in original_heavy and a.name not in BACKBONE and a.element and a.element.symbol!='H']
        if len(original)<3 or not added:raise ValueError('Template initialization needs three original alignment atoms and missing sidechain atoms')
        if any(a.name not in lookup for a in added):raise ValueError('Installed template lacks a missing atom')
        moving=np.array([lookup[a.name] for a in original]);target=np.array([positions[a.index] for a in original])
        origin=moving.mean(axis=0);destination=target.mean(axis=0)
        u,sv,vt=np.linalg.svd((moving-origin).T@(target-destination))
        if sv[1]<1e-10:raise ValueError('Original template alignment atoms are collinear')
        correction=np.eye(3);correction[-1,-1]=np.linalg.det(u@vt)
        rotation=u@correction@vt
        changes=[]
        for a in added:
            previous=list(positions[a.index]*10)
            xyz=(np.array(lookup[a.name])-origin)@rotation+destination
            positions[a.index]=Vec3(*xyz)
            changes.append({'key':list(atom_key(a)),'before_xyz_A':previous,'template_xyz_A':list(xyz*10)})
        records.append({'selector':selector,'resname':residue.name,'reason':reason.strip(),
            'template_file':str(template_file),'template_sha256':hashlib.sha256(template_file.read_bytes()).hexdigest(),
            'alignment_atoms':[a.name for a in original],'alignment_rmsd_A':float(np.sqrt(np.mean(np.sum(((moving-origin)@rotation+destination-target)**2,axis=1)))*10),
            'attempts':1,'changes':changes,'original_heavy_atoms_preserved':True,
            'scope':'one deterministic local template initialization, not an experimental conformation'})
    fixer.positions=positions*unit.nanometer
    return records
