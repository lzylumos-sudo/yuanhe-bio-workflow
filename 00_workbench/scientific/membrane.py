"""All-atom membrane building, GROMACS execution/restart, and trajectory analysis.

OpenMM builds the solvated membrane; GAFF2/HF-RESP parameterises the ligand;
ParmEd exports the same System to GROMACS. No surrogate energies or trajectories.
"""
from __future__ import annotations
import json,math,os,re,subprocess,time,uuid,hashlib
import functools
import tempfile
from pathlib import Path
from . import artifacts as w
from .artifacts import within
from . import md_recovery as recovery

AMINO={'ALA','ARG','ASN','ASP','ASH','CYS','CYX','GLN','GLU','GLH','GLY','HIS','HID','HIE','HIP','ILE','LEU','LYS','LYN','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'}
def topology_scope(path, structure):
    """Reject export syntax outside this project's narrow ParmEd topology path."""
    supported = {'defaults', 'atomtypes', 'moleculetype', 'atoms', 'bonds',
                 'pairs', 'angles', 'dihedrals', 'settles', 'exclusions',
                 'system', 'molecules'}
    issues = []; section = ''; conditional = False; saw_else = False; defaults = []; pairs = []
    molecule = None; molecule_names = set(); local_pairs = set()
    if getattr(structure, 'unknown_functional', False):
        issues.append('ParmEd detected an unknown functional form')
    if any(getattr(atom.atom_type, 'nbfix', {}) for atom in structure.atoms):
        issues.append('NBFIX overrides are unsupported')
    for raw in path.read_text().splitlines():
        line = raw.split(';', 1)[0].strip()
        if not line: continue
        if line.startswith('#'):
            if line == '#ifdef FLEXIBLE' and not conditional: conditional = True; saw_else = False
            elif line == '#else' and conditional and not saw_else: saw_else = True
            elif line == '#endif' and conditional: conditional = False
            else: issues.append('Unsupported preprocessor directive: '+line)
            continue
        if line.startswith('['):
            section = line.strip('[] ').strip()
            if section not in supported: issues.append('Unsupported topology section: '+section)
            continue
        fields = line.split()
        if section == 'defaults': defaults.append(fields)
        elif section == 'moleculetype':
            if len(fields) != 2 or fields[1] != '3':
                issues.append('Only nrexcl=3 molecule types are supported')
            molecule=fields[0];local_pairs=set()
            if molecule in molecule_names: issues.append('Duplicate molecule type: '+molecule)
            molecule_names.add(molecule)
        elif section == 'pairs':
            pairs.append(fields)
            if len(fields) not in (3, 5) or fields[2] != '1':
                issues.append('Only standard function-1 pairs are supported')
            try:
                pair=tuple(sorted((int(fields[0]),int(fields[1]))))
                if molecule is None or pair[0]<=0 or pair[0]==pair[1] or pair in local_pairs:
                    raise ValueError('Duplicate, self, nonpositive, or unscoped pair')
                local_pairs.add(pair)
                if len(fields)==5 and not all(math.isfinite(float(v)) for v in fields[3:]):
                    raise ValueError('Nonfinite explicit pair parameters')
            except (ValueError,IndexError) as exc: issues.append(str(exc))
    if conditional: issues.append('Unclosed FLEXIBLE conditional')
    if len(defaults) != 1:
        issues.append('Exactly one defaults record is required')
    else:
        row = defaults[0]
        try:
            if len(row) != 5 or row[:2] != ['1', '2'] or row[2] not in ('yes', 'no'):
                raise ValueError('Unsupported nonbonded function/combination rule')
            if not all(math.isfinite(float(v)) for v in row[3:]):
                raise ValueError('Nonfinite nonbonded defaults')
            if abs(float(row[4])-1/1.2) > 1e-6:
                raise ValueError('Unsupported electrostatic 1-4 scale')
            expected = 1.0 if row[2] == 'no' else 0.5
            if abs(float(row[3])-expected) > 1e-6:
                raise ValueError('Unsupported LJ defaults representation')
            if row[2] == 'no' and any(len(pair) != 5 for pair in pairs):
                raise ValueError('gen-pairs=no requires explicit sigma and epsilon for each pair')
        except (ValueError, IndexError) as exc: issues.append(str(exc))
    return {'passed': not issues, 'issues': issues, 'defaults': defaults,
            'scope': 'Restricted Amber/GAFF export; explicit pairs are audited numerically without changing scales'}


def export_gromacs_topology(structure,folder):
    import parmed
    exported=parmed.gromacs.GromacsTopologyFile.from_structure(structure)
    if exported.combining_rule!='lorentz':
        raise ValueError('Expected Amber Lorentz-Berthelot combining rule')
    exported.defaults.comb_rule=2
    exported.defaults.fudgeQQ=1/1.2
    # Explicit pairs already carry their scaled epsilon.
    exported.defaults.fudgeLJ=0.5 if exported.defaults.gen_pairs=='yes' else 1.0
    exported.write(str(folder/'system.top'))
    structure.save(str(folder/'system.gro'),overwrite=False)
    return parmed.load_file(str(folder/'system.top'),xyz=str(folder/'system.gro'))

def compare_nonbonded(source, restored):
    """Return an audit; exceptions include exclusions, with atom indices intact.

    This checks mass and nonbonded serialization only. It does not establish
    energy, bonded-force, integrator, or scientific equivalence.
    """
    from openmm import unit
    limits = {'mass_Da': 1e-5, 'charge_e': 1e-7,
              'sigma_nm': 1e-8, 'epsilon_kJ_mol': 1e-6,
              'charge_product_e2': 1e-7}
    report = {'schema': 'yuanhe.gromacs-nonbonded-export/1',
              'scope': 'particle masses, nonbonded particle parameters, and complete exception/exclusion mapping; no dynamics or scientific validation',
              'absolute_tolerances': limits, 'maximum_absolute_deltas': {},
              'issues': [], 'passed': False}
    def issue(message, **details):
        report['issues'].append({'message': message, **details})
    def number(value, units):
        return float(value.value_in_unit(units))
    def match(key, a, b, **details):
        if not math.isfinite(a) or not math.isfinite(b):
            issue('Nonfinite parameter', parameter=key, **details); return
        delta = abs(a-b)
        report['maximum_absolute_deltas'][key] = max(delta, report['maximum_absolute_deltas'].get(key, 0.0))
        if delta > limits[key]:
            issue('Parameter differs beyond serialization tolerance', parameter=key,
                  source=a, restored=b, absolute_delta=delta, **details)
    count = source.getNumParticles()
    report['source_particles'] = count
    report['restored_particles'] = restored.getNumParticles()
    if count != restored.getNumParticles():
        issue('Particle count differs'); return report
    forces = []
    for label, system in [('source', source), ('restored', restored)]:
        found = [f for f in system.getForces() if type(f).__name__ == 'NonbondedForce']
        if len(found) != 1:
            issue('Exactly one NonbondedForce is required', system=label); return report
        standard = {'NonbondedForce', 'HarmonicBondForce', 'HarmonicAngleForce',
                    'PeriodicTorsionForce', 'CMMotionRemover'}
        custom = [type(f).__name__ for f in system.getForces()
                  if type(f).__name__ not in standard]
        if custom:
            issue('Unsupported force classes in export audit', system=label, forces=custom); return report
        force = found[0]
        if force.getNumParticleParameterOffsets() or force.getNumExceptionParameterOffsets():
            issue('Parameter offsets are unsupported', system=label); return report
        if any(system.isVirtualSite(i) for i in range(count)):
            issue('Virtual sites are unsupported by this export audit', system=label); return report
        if force.getNumParticles() != count:
            issue('Force particle count differs', system=label); return report
        forces.append(force)
    first, second = forces
    for i in range(count):
        match('mass_Da', number(source.getParticleMass(i), unit.dalton),
              number(restored.getParticleMass(i), unit.dalton), atom=i)
        a, b = first.getParticleParameters(i), second.getParticleParameters(i)
        for offset, key, units in [(0, 'charge_e', unit.elementary_charge),
                                   (1, 'sigma_nm', unit.nanometer),
                                   (2, 'epsilon_kJ_mol', unit.kilojoule_per_mole)]:
            match(key, number(a[offset], units), number(b[offset], units), atom=i)
    def exceptions(force, label):
        result = {}
        for i in range(force.getNumExceptions()):
            a, b, q, sigma, epsilon = force.getExceptionParameters(i)
            pair = tuple(sorted((int(a), int(b))))
            if pair in result or pair[0] == pair[1]:
                issue('Duplicate or self exception', system=label, pair=pair)
            result[pair] = (number(q, unit.elementary_charge**2),
                            number(sigma, unit.nanometer),
                            number(epsilon, unit.kilojoule_per_mole))
        return result
    a, b = exceptions(first, 'source'), exceptions(second, 'restored')
    report['source_exceptions'] = len(a); report['restored_exceptions'] = len(b)
    missing, extra = sorted(a.keys()-b.keys()), sorted(b.keys()-a.keys())
    report['missing_exception_count'] = len(missing); report['extra_exception_count'] = len(extra)
    if missing or extra:
        issue('Exception/exclusion index sets differ', missing_examples=missing[:20], extra_examples=extra[:20])
    for pair in a.keys() & b.keys():
        match('charge_product_e2', a[pair][0], b[pair][0], pair=pair)
        match('epsilon_kJ_mol', a[pair][2], b[pair][2], pair=pair)
        # Sigma has no physical contribution when both LJ epsilons are zero.
        if a[pair][2] != 0 or b[pair][2] != 0:
            match('sigma_nm', a[pair][1], b[pair][1], pair=pair)
    report['zero_epsilon_sigma_policy'] = 'Sigma is ignored only for exceptions with exactly zero epsilon in both systems'
    report['passed'] = not report['issues']
    report['issue_count'] = len(report['issues'])
    report['issues'] = report['issues'][:100]
    return report


def number(p,key,default,lo,hi):
 v=float(p.get(key,default))
 if not math.isfinite(v) or not lo<=v<=hi:raise ValueError(f'{key} must be within {lo}–{hi}')
 return v

def rotation(normal):
 import numpy as np
 n=np.asarray(normal,dtype=float)
 if n.shape!=(3,) or not np.isfinite(n).all() or np.linalg.norm(n)<1e-8:raise ValueError('Invalid membrane normal')
 n=n/np.linalg.norm(n);z=np.array([0.,0.,1.]);v=np.cross(n,z);c=float(n@z)
 if c>1-1e-10:return np.eye(3)
 if c<-1+1e-10:return np.diag([1.,-1.,-1.])
 k=np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]])
 return np.eye(3)+k+k@k/(1+c)

def system_dir(d,ident):
 if not re.fullmatch(r'[A-Za-z0-9_-]{1,100}',str(ident)):raise ValueError('Invalid system identifier')
 return d/'md_systems'/ident

def execute(argv,cwd,timeout=604800,input_text=None):
 print(json.dumps({'argv':list(map(str,argv)),'cwd':str(cwd)},ensure_ascii=False),flush=True)
 p=subprocess.run(list(map(str,argv)),cwd=cwd,input=input_text,text=True,timeout=timeout,pass_fds=w.lease_fds())
 if p.returncode:raise RuntimeError(f'External program exited {p.returncode}; inspect the log')

def add_restraints(top):
 """Restrain solute heavy atoms using molecule-local indices, never global indices."""
 lines=top.read_text().splitlines();result=[];section='';rest=[]
 def flush():
  if rest:
   result.extend(['#ifdef POSRES','[ position_restraints ]','; atom type fx fy fz']+[f'{i} 1 POSRES_FC POSRES_FC POSRES_FC' for i in rest]+['#endif',''])
   rest.clear()
 for line in lines:
  match=re.match(r'\s*\[\s*([^]]+)\s*\]',line)
  if match:
   nxt=match.group(1).strip()
   if nxt in ('moleculetype','system','molecules'):flush()
   section=nxt
  if section=='atoms' and line.strip() and not line.lstrip().startswith((';','#','[')):
   fields=line.split(';')[0].split()
   if len(fields)>=8 and fields[3] in AMINO|{'LIG'} and float(fields[7])>2:rest.append(int(fields[0]))
  result.append(line)
 flush();top.write_text('\n'.join(result)+'\n')

def normalize_lipid_rounding(topology,system,lipid):
 """Correct only tiny residue charge rounding in nominally neutral lipids."""
 from openmm import unit
 force=next(f for f in system.getForces() if type(f).__name__=='NonbondedForce')
 original_charges=[float(force.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)) for i in range(force.getNumParticles())]
 edits=[];lipid_count=0
 for residue in topology.residues():
  if residue.name not in {lipid,lipid[:3]}:continue
  lipid_count+=1
  atoms=list(residue.atoms());charge=sum(float(force.getParticleParameters(a.index)[0].value_in_unit(unit.elementary_charge)) for a in atoms)
  if abs(charge)>1e-5:raise ValueError('Lipid charge differs materially from neutral; automatic rounding correction refused')
  if abs(charge)<1e-12:continue
  atom=next((a for a in atoms if a.name=='P'),None)
  if atom is None:raise ValueError('Lipid phosphate atom missing')
  q,sigma,epsilon=force.getParticleParameters(atom.index)
  force.setParticleParameters(atom.index,q-charge*unit.elementary_charge,sigma,epsilon)
  edits.append({'residue_index':residue.index,'residue_name':residue.name,'atom_index':atom.index,'atom_name':atom.name,'original_residue_charge_e':charge,'delta_charge_e':-charge})
 if not lipid_count:raise ValueError('No lipid residues matched the selected membrane model')
 # Coulomb exceptions store charge products, not references to particle
 # charges. Update those products to preserve their original 1-4 scaling.
 updated={e['atom_index'] for e in edits};exception_count=0
 for i in range(force.getNumExceptions()):
  a,b,qprod,sigma,epsilon=force.getExceptionParameters(i)
  if a not in updated and b not in updated:continue
  old=original_charges[a]*original_charges[b]
  new=float(force.getParticleParameters(a)[0].value_in_unit(unit.elementary_charge))*float(force.getParticleParameters(b)[0].value_in_unit(unit.elementary_charge))
  if old==0:
   if new!=0:raise ValueError('Cannot infer zero-charge exception scaling')
   continue
  force.setExceptionParameters(i,a,b,qprod*(new/old),sigma,epsilon);exception_count+=1
 return {'updated_coulomb_exceptions':exception_count,'lipid_residue_count':lipid_count,'policy':'Neutral-lipid rounding only, absolute residue charge <=1e-5 e; residual assigned to phosphorus; other parameters unchanged','edits':edits,'total_delta_e':sum(e['delta_charge_e'] for e in edits)}

def requested_poses(p):
 selections=p.get('selected_poses')
 if selections is None:
  selections=[{'compound_id':v} for v in (p.get('compound_ids') or [p.get('compound_id')])]
 if not isinstance(selections,list) or not selections or any(not isinstance(s,dict) or not isinstance(s.get('compound_id'),str) or not s['compound_id'] or any(s.get(k) is not None and not isinstance(s[k],str) for k in ('pose_id','sdf')) for s in selections):
  raise ValueError('Choose at least one screened candidate and pose')
 if len({s['compound_id'] for s in selections})!=len(selections):raise ValueError('Choose one pose per candidate')
 return [{k:s[k] for k in ('compound_id','pose_id','sdf') if s.get(k)} for s in selections]

def previous_skips(d):
 rows=[]
 for path in (d/'operations').glob('*/skipped_pose.json'):
  rows.append(w.read(path))
 for path in (d/'operations').glob('*/batch.json'):
  rows.extend(row for row in w.read(path,{}).get('candidates',[]) if row.get('status')=='skipped')
 for path in (d/'md_systems').glob('*/system.json'):
  meta=w.read(path,{})
  if meta.get('status')=='skipped':
   rows.append({'compound_id':meta['compound_id'],'pose_id':meta.get('pose_id'),'sdf':meta.get('parameters',{}).get('sdf'),'reason':meta.get('error','Previously skipped')})
 return rows

def skip_reason(selection,records):
 for record in records:
  if record.get('compound_id')==selection['compound_id'] and all(not selection.get(k) or not record.get(k) or selection[k]==record[k] for k in ('pose_id','sdf')):
   return record.get('reason') or 'Previously skipped'

def build(d,c,p,out):
 from .ligand_identity import CandidateRejected
 candidates=requested_poses(p)
 skips=previous_skips(d)
 if len(candidates)==1:
  selected=candidates[0]
  try:
   reason=skip_reason(selected,skips)
   if reason:raise CandidateRejected(reason)
   return build_one(d,c,{**p,**selected},out)
  except CandidateRejected as exc:
   w.atomic(out/'skipped_pose.json',{**selected,'reason':str(exc)})
   raise
 results=[]
 batch={'candidates':results,'planned':len(candidates)}
 existing={r['compound_id'] for path in (d/'md_systems').glob('*/system.json') if (r:=w.read(path)).get('status')!='skipped'}
 limit=(c.get('research') or {}).get('md_limit')
 for index,selected in enumerate(candidates):
  compound=selected['compound_id']
  operation=out/('candidate_'+str(index+1));operation.mkdir()
  try:
   reason=skip_reason(selected,skips)
   if reason:raise CandidateRejected(reason)
   if limit is not None and compound not in existing and len(existing)>=limit:
    results.append({**selected,'status':'not_started','reason':'MD candidate budget reached'})
    continue
   result=build_one(d,c,{**p,**selected},operation)
   results.append({**selected,'status':'built',**result})
   existing.add(compound)
  except Exception as exc:
   rejected=isinstance(exc,CandidateRejected)
   status='skipped' if rejected else 'failed'
   record=w.read(operation/'result.json',{})
   if record.get('system_id'):
    system_file=d/'md_systems'/record['system_id']/'system.json'
    system=w.read(system_file,{})
    if system.get('status')=='building':
     w.atomic(system_file,{**system,'status':status,'error':str(exc)})
   results.append({**record,**selected,'status':status,'reason':str(exc)})
   if not rejected:raise
  finally:
   w.atomic(out/'batch.json',batch)
 if not any(row['status']=='built' for row in results):raise CandidateRejected('No selected candidate was built; inspect batch.json')
 return {'candidates':results,'built':sum(row['status']=='built' for row in results)}

def build_one(d,c,p,out):
 """Thin UI adapter: verify stage artifacts, then use the standalone engine."""
 from webui import workflow
 workflow.require(d,'screening');workflow.require(d,'docking')
 from .validation import effective_candidates
 rows=effective_candidates(d)
 from .ligand_identity import checked_pose,select_screening_row,registered_molecule
 row=select_screening_row(rows,p)
 registry=registered_molecule(row,w.read(d/'docking/input_molecules.json',[]))
 row={**row,'molecule_id':registry['id'],'smiles':registry['smiles']}
 p={**p,'sdf':row['sdf'],'pose_id':row.get('pose_id')}
 checked_pose(row['smiles'],within(d,row['sdf']))
 from .md_cli import export_bundle
 receptor,comparison=pose_receptor(d,c,row,p)
 if comparison:p={**p,'receptor_comparison':comparison}
 bundle=export_bundle(d/'md_handoffs'/('H_'+uuid.uuid4().hex[:12]),row,receptor,within(d,row['sdf']),p,{'gmx':c['gmx'],'seed':c['seed'],'md_task_timeout_seconds':recovery.timeout_seconds(c), **({ 'md_backup_root':c['md_backup_root']} if c.get('md_backup_root') else {})}, {'run_id':d.name,'source_revision':w.read(d/'active_source_revision.json'),'screening_stage_sha256':w.digest(d/'screening/stage.json'),'docking_stage_sha256':w.digest(d/'docking/stage.json')})
 return build_prepared(d,c,{**p,'handoff_bundle':str(bundle.relative_to(d))},out,row,within(d,row['sdf']),receptor,w.read(d/'active_source_revision.json'))

def pose_receptor(d,c,row,p):
 receptor=d/'docking/receptor.pdb'
 if c.get('research'):
  proof=row.get('research_receptor',{});receptor=Path(proof.get('path',''))
  if not receptor.is_file() or w.digest(receptor)!=proof.get('sha256'):raise ValueError('Selected pose receptor provenance changed')
 if p.get('use_reviewed_md_receptor'):
  from .ligand_identity import compare_receptors
  reviewed=c.get('receptor_review') or {}
  prepared=within(d,c.get('docking_receptor') or '')
  if not reviewed.get('reviewed') or w.digest(prepared)!=reviewed.get('sha256'):
   raise ValueError('Review the prepared MD receptor and verify its recorded hash')
  comparison=compare_receptors(receptor,prepared)
  return prepared,{**comparison,'pose_receptor_sha256':w.digest(receptor),'md_receptor_sha256':w.digest(prepared),'pH':reviewed.get('pH')}
 return receptor,None

def build_prepared(d,c,p,out,row,ligand_path,receptor,source_revision=None):
 """Build from explicit screened pose/receptor files; no UI service required."""
 from .ligand_identity import checked_pose, CandidateRejected
 receptor_integrity=w.peptide_geometry(receptor)
 w.atomic(out/'receptor_integrity.json',receptor_integrity)
 if not receptor_integrity['passed']:raise ValueError('Receptor peptide connectivity failed before parameterization; explicit preparation is required')
 if receptor_integrity['exploratory_fragment_marker'] and p.get('exploratory_ack') is not True:raise ValueError('Artificial receptor termini require explicit exploratory acknowledgement')
 from openmm.app import PDBFile
 pdb=PDBFile(str(receptor))
 receptor_topology=w.peptide_topology_audit(pdb.topology,pdb.positions)
 if not receptor_topology['passed']:raise ValueError('Receptor topology contains a long peptide bond before parameterization')
 mol=checked_pose(row.get('smiles'),ligand_path)
 recovery.check_cuda(c['gmx'])
 import numpy as np
 from rdkit import Chem
 from openff.toolkit import Molecule
 from openff.units import unit as offunit
 from openmm import unit,Platform,XmlSerializer
 from openmm.app import PDBFile,Modeller,ForceField,PME,HBonds
 from openmmforcefields.generators import GAFFTemplateGenerator
 import parmed
 if row.get('qualification')!='formal' and not p.get('exploratory_ack'):raise ValueError('Exploratory acknowledgement required')
 if not p.get('orientation_reviewed') or not p.get('orientation_source','').strip():raise ValueError('Review membrane orientation and provide its source or selection rationale')
 center=np.asarray(p.get('center'),dtype=float)
 if center.shape!=(3,) or not np.isfinite(center).all():raise ValueError('Invalid membrane center')
 rot=rotation(p.get('normal'))
 lipid=p.get('lipid','POPE')
 if lipid not in {'POPE','POPC','DPPC','DOPC'}:raise ValueError('Unsupported lipid')
 salt=number(p,'salt_M',.15,0,1);padding=number(p,'padding_nm',1.2,1,3)
 temp=number(p,'temperature_K',310,273,350)
 production=number(p,'production_ns',500,.01,1000);equil=number(p,'equilibration_ns',2,.1,100)
 output_interval=number(p,'output_interval_ps',10,.002,1000);checkpoint_minutes=number(p,'checkpoint_minutes',2,.1,60)
 qm_threads=p.get('qm_threads',4);velocity_seed=p.get('replica_seed',17)
 if type(qm_threads)!=int or qm_threads<1:raise ValueError('qm_threads must be a positive integer')
 if type(velocity_seed)!=int or not 1<=velocity_seed<=2147483647:raise ValueError('Initial velocity seed must be a positive integer')
 gpu_id=str(p.get('gpu_id','0'))
 if not gpu_id.isdigit():raise ValueError('Choose one nonnegative GPU device index')
 if not str(p.get('alignment_selection','protein and backbone')).strip():raise ValueError('Stable protein alignment selection is required')
 p={**p,'output_interval_ps':output_interval,'checkpoint_minutes':checkpoint_minutes,'qm_threads':qm_threads,'replica_seed':velocity_seed,'gpu_id':gpu_id}
 ident='MD_'+uuid.uuid4().hex[:12];folder=system_dir(d,ident);folder.mkdir(parents=True)
 import shutil
 shutil.copyfile(ligand_path,folder/'ligand.sdf');shutil.copyfile(receptor,folder/'receptor.pdb')
 meta={'source_revision':source_revision,'receptor_preparation_review':c.get('receptor_review'),'molecule_id':row.get('molecule_id'),'id':ident,'compound_id':row['compound_id'],'state_id':row.get('state_id'),'pose_id':row.get('pose_id'),'qualification':row.get('qualification'),'qualification_provenance':row.get('qualification_provenance'),'status':'building','source_hashes':{'receptor':w.digest(receptor),'ligand':w.digest(ligand_path)},'parameters':{**p,'temperature_K':temp,'production_ns':production,'equilibration_ns':equil},'force_fields':['amber14-all.xml','amber14/tip3p.xml','gaff-2.11'],'membrane_model':lipid+' single-lipid idealised bilayer','orientation_rotation':rot.tolist(),'orientation_center_A':center.tolist(),'scientific_validation':'requires_review'}
 if row.get('research_compound_id'):meta['research_compound_id']=row['research_compound_id']
 w.atomic(folder/'system.json',meta);w.atomic(out/'result.json',{'system_id':ident})
 mol=Chem.AddHs(mol,addCoords=True)
 off=Molecule.from_rdkit(mol,allow_undefined_stereo=False)
 off.name='LIG'
 for atom in off.atoms:atom.metadata['residue_name']='LIG'
 import sys
 shared=next((parent/'05_molecular_dynamics' for parent in Path(__file__).resolve().parents if (parent/'05_molecular_dynamics/modules').is_dir()),None)
 if shared is None:raise RuntimeError('Shared 05_molecular_dynamics source is required')
 sys.path.insert(0,str(shared))
 from modules.parameterization.hf_resp import compute,amber_path,qm_monitor
 amber_path()
 if p.get('mmpbsa',{}).get('enabled'):
  from modules.analysis.mmpbsa import pb_input
  pb=p['mmpbsa']
  if not pb.get('membrane'):raise ValueError('MurJ requires membrane-aware PB settings')
  start=float(pb.get('start_ns',400));end=float(pb.get('end_ns',500));stride=pb.get('stride',10)
  if not 0<=start<end<=production or type(stride)!=int or stride<1:raise ValueError('PB sampling window must lie within production; stride must be a positive integer')
  pb_input(pb,2,':1',':2')
 print('MD_BUILD: HF/6-31G* ESP and two-stage RESP',flush=True)
 try:
  q,resp_record=compute(mol,folder/'resp',p)
 except qm_monitor.NonConverged as exc:
  w.atomic(folder/'system.json',{**meta,'status':'skipped','error':str(exc)})
  raise CandidateRejected(str(exc)) from exc
 off.partial_charges=q*offunit.elementary_charge
 charges=off.partial_charges.m_as(offunit.elementary_charge)
 if not np.isfinite(charges).all() or abs(float(sum(charges))-Chem.GetFormalCharge(mol))>1e-4:raise ValueError('Ligand partial charges do not match its formal charge')
 meta['ligand_chemistry']={'isomeric_smiles':Chem.MolToSmiles(Chem.RemoveHs(mol),isomericSmiles=True),'formal_charge':Chem.GetFormalCharge(mol),'partial_charge_sum':float(sum(charges)),'charge_method':'HF/6-31G* two-stage RESP','resp':resp_record,'protonation':'as screened; no pH state enumeration','exploratory':row.get('qualification')!='formal'}
 w.atomic(folder/'system.json',meta)
 off.to_file(str(folder/'parameterized_ligand.sdf'),file_format='sdf')
 gaff=GAFFTemplateGenerator(molecules=off,forcefield='gaff-2.11',cache=str(folder/'gaff-cache.json'))
 def checked_user_charges(molecule):
  if molecule.partial_charges is None or not np.allclose(molecule.partial_charges.m_as(offunit.elementary_charge),q,atol=1e-8,rtol=0):raise ValueError('GAFF must retain RESP charges')
  return True
 gaff._molecule_has_user_charges=checked_user_charges
 ff=ForceField('amber14-all.xml','amber14/tip3p.xml');ff.registerTemplateGenerator(gaff.generator)
 meta['receptor_integrity']={**receptor_integrity,'topology':receptor_topology,'scope':'exploratory_artificial_chain_termini' if receptor_integrity['exploratory_fragment_marker'] else 'reviewed_receptor'}
 w.atomic(folder/'system.json',meta)
 model=Modeller(pdb.topology,pdb.positions)
 coords=(np.asarray(pdb.positions.value_in_unit(unit.angstrom))-center)@rot.T
 model.positions=coords*unit.angstrom
 # Receptor has already been explicitly prepared and reviewed by the UI.
 lt=off.to_topology().to_openmm()
 for res in lt.residues():res.name='LIG'
 lcoords=(off.conformers[0].m_as(offunit.angstrom)-center)@rot.T
 model.add(lt,lcoords*unit.angstrom)
 import random
 random.seed(c['seed']);np.random.seed(c['seed'])
 print('MD_BUILD: adding lipid bilayer, solvent and ions',flush=True)
 # OpenMM's insertion relaxation uses a short minimization and an unseeded
 # 1 fs integrator. Use a reproducible, more conservative 0.5 fs relaxation
 # with the same elapsed relaxation time, and retain this policy in metadata.
 import openmm.app.modeller as modeller_module
 old_integrator=modeller_module.LangevinIntegrator;old_minimizer=modeller_module.LocalEnergyMinimizer
 class InsertionIntegrator(old_integrator):
  def __init__(self,temperature,friction,step):
   super().__init__(temperature,friction,step/2);self.setRandomNumberSeed(int(c['seed']))
  def step(self,n):return super().step(n*2)
 class InsertionMinimizer:
  @staticmethod
  def minimize(context,tolerance,maxIterations):return old_minimizer.minimize(context,tolerance,max(300,maxIterations))
 from modules.md.openmm_engine import platform_for
 platform,properties=platform_for({'platform':p.get('platform','auto'),'require_gpu':True,'precision':p.get('precision','mixed'),'device_index':p.get('gpu_id','0'),'cpu_threads':4})
 for key,value in properties.items():platform.setPropertyDefaultValue(key,value)
 meta['membrane_builder']={'platform':platform.getName(),'properties':properties,'seed':c['seed'],'insertion_timestep_fs':0.5,'initial_minimization_max_iterations':300,'insertion_elapsed_time':'same as OpenMM 8.5.1 default; twice as many integration steps'}
 w.atomic(folder/'system.json',meta)
 try:
  modeller_module.LangevinIntegrator=InsertionIntegrator;modeller_module.LocalEnergyMinimizer=InsertionMinimizer
  model.addMembrane(ff,lipidType=lipid,minimumPadding=padding*unit.nanometer,ionicStrength=salt*unit.molar,membraneCenterZ=0*unit.nanometer,platform=platform)
 finally:
  modeller_module.LangevinIntegrator=old_integrator;modeller_module.LocalEnergyMinimizer=old_minimizer
 print('MD_BUILD: exporting parameterized system',flush=True)
 # Preserve bond/angle terms for ParmEd. GROMACS applies H-bond constraints
 # and SETTLE from the exported topology at runtime.
 system=ff.createSystem(model.topology,nonbondedMethod=PME,nonbondedCutoff=1*unit.nanometer,constraints=None,rigidWater=False)
 force=next(f for f in system.getForces() if type(f).__name__=='NonbondedForce')
 ligand_ids=[a.index for a in model.topology.atoms() if a.residue.name=='LIG']
 actual=[float(force.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)) for i in ligand_ids]
 if not np.allclose(actual,q,atol=1e-6,rtol=0):raise ValueError('Final membrane topology changed RESP charges')
 meta['lipid_charge_rounding']=normalize_lipid_rounding(model.topology,system,lipid)
 w.atomic(folder/'system.json',meta)
 structure=parmed.openmm.load_topology(model.topology,system,xyz=model.positions)
 # ParmEd constructs atoms from element masses; preserve the source System
 # masses explicitly rather than substituting a different mass table.
 if len(structure.atoms)!=system.getNumParticles():raise ValueError('Export particle count differs')
 for index,atom in enumerate(structure.atoms):atom.mass=float(system.getParticleMass(index).value_in_unit(unit.dalton))
 # Save the complete pre-export model so converter failures retain evidence.
 (folder/'system.xml').write_text(XmlSerializer.serialize(system))
 with (folder/'system.pdb').open('w') as f:PDBFile.writeFile(model.topology,model.positions,f,keepIds=True)
 structure.save(str(folder/'system.prmtop'),overwrite=False)
 converted=export_gromacs_topology(structure,folder)
 if not np.allclose([a.charge for a in converted.atoms],[a.charge for a in structure.atoms],atol=1e-6,rtol=0):raise ValueError('Topology conversion changed atom charges')
 # Reconstruct parameters only: no Context, energy evaluation, or dynamics.
 # This System is discarded after the nonbonded/mass audit; bonded water
 # terms from SETTLE reconstruction do not establish full force equivalence.
 export_scope=topology_scope(folder/'system.top',converted)
 w.atomic(folder/'gromacs_export_audit.json',{'passed':False,'topology_scope':export_scope})
 if not export_scope['passed']:raise ValueError('Unsupported GROMACS export form; inspect gromacs_export_audit.json')
 restored=converted.createSystem(nonbondedMethod=PME,nonbondedCutoff=1*unit.nanometer,constraints=None,rigidWater=False)
 export_audit=compare_nonbonded(system,restored)
 export_audit['topology_scope']=export_scope
 export_audit['mass_policy']='Preserve each original OpenMM System particle mass before serialization'
 export_audit['independence']='Same-library roundtrip audit; not independent engine or full bonded-energy equivalence'
 w.atomic(folder/'gromacs_export_audit.json',export_audit)
 if not export_audit['passed']:raise ValueError('GROMACS mass/nonbonded export differs; inspect gromacs_export_audit.json')
 meta['gromacs_export_audit']={'path':'gromacs_export_audit.json','sha256':w.digest(folder/'gromacs_export_audit.json'),'passed':True,'scope':export_audit['scope']}
 w.atomic(folder/'system.json',meta)
 del restored
 add_restraints(folder/'system.top')
 (folder/'system.xml').write_text(XmlSerializer.serialize(system))
 with (folder/'system.pdb').open('w') as f:PDBFile.writeFile(model.topology,model.positions,f,keepIds=True)
 groups={'System':[],'Protein':[],'Backbone':[],'Ligand':[],'Solute':[]}
 for atom in model.topology.atoms():
  i=atom.index+1;groups['System'].append(i)
  if atom.residue.name in AMINO:
   groups['Protein'].append(i);groups['Solute'].append(i)
   if atom.name in ('N','CA','C'):groups['Backbone'].append(i)
  elif atom.residue.name=='LIG':groups['Ligand'].append(i);groups['Solute'].append(i)
 if not groups['Protein'] or not groups['Ligand']:raise ValueError('Exported protein or ligand atom group is empty')
 with (folder/'index.ndx').open('w') as f:
  for key,values in groups.items():f.write('[ '+key+' ]\n'+'\n'.join(' '.join(map(str,values[i:i+15])) for i in range(0,len(values),15))+'\n')
 import importlib.metadata as im
 versions={}
 for package in ['openmm','parmed','openff-toolkit','openmmforcefields','rdkit','MDAnalysis']:
  try:versions[package]=im.version(package)
  except im.PackageNotFoundError:versions[package]='unknown'
 meta['software_versions']=versions
 meta['box_vectors_nm']=np.asarray(model.topology.getPeriodicBoxVectors().value_in_unit(unit.nanometer)).tolist()
 meta['padding_nm']=padding
 # GRO and topology must retain identical ligand order, including same-element atoms.
 ligand_names=[a.name for a in structure.atoms if a.residue.name=='LIG']
 if [a.name for a in converted.atoms if a.residue.name=='LIG']!=ligand_names:
  raise ValueError('Exported ligand atom order differs from bound pose')
 meta['ligand_atom_order']=ligand_names
 from collections import Counter
 meta['residue_counts']=dict(Counter(r.name for r in model.topology.residues()))
 from yuanhe.protocols import membrane as protocol_identity
 meta['protocol']=protocol_identity(meta['parameters'])
 meta['software_identity']=__import__('yuanhe.version',fromlist=['identity']).identity()
 meta['forcefield_parameter_files']={str(x):w.digest(x) for x in folder.rglob('*') if x.is_file() and x.suffix in {'.xml','.itp','.top','.prmtop','.frcmod'}}
 meta['net_charge_e']=sum(float(system.getForce(i).getParticleParameters(j)[0].value_in_unit(unit.elementary_charge)) for i in range(system.getNumForces()) if system.getForce(i).__class__.__name__=='NonbondedForce' for j in range(system.getNumParticles()))
 if abs(meta['net_charge_e'])>1e-3:raise ValueError('Built system is not neutral')
 if meta['residue_counts'].get('LIG')!=1:raise ValueError('Exactly one ligand required')
 meta.update(status='built',atom_count=system.getNumParticles(),groups=groups,files={name:w.digest(folder/name) for name in ['system.top','system.gro','system.prmtop','system.xml','system.pdb','index.ndx','ligand.sdf','receptor.pdb','gromacs_export_audit.json']})
 w.atomic(folder/'system.json',meta)
 return {'system_id':ident,'atom_count':system.getNumParticles(),'note':'Membrane and topology built; review the system before minimization/Equilibration'}

def mdp(phase,p,seed):
 temp=float(p['temperature_K']);ns=float(p['production_ns'] if phase=='production' else p['equilibration_ns'])
 em=phase=='em';nvt=phase=='nvt';restrained=phase!='production'
 steps=5000 if em else max(1,round((.1 if nvt else ns if phase=='production' else ns/2)*500000))
 lines=['integrator = '+('steep' if em else 'md'),f'nsteps = {steps}','dt = 0.002','emtol = 1000','emstep = 0.01','cutoff-scheme = Verlet','nstlist = 20','rlist = 1.0','coulombtype = PME','rcoulomb = 1.0','vdwtype = Cut-off','rvdw = 1.0','DispCorr = EnerPres','pbc = xyz','constraints = h-bonds','constraint-algorithm = lincs','nstenergy = 500','nstlog = 500','nstxout-compressed = '+str(round(float(p.get('output_interval_ps',10))/.002)),'compressed-x-grps = System','nstxout = 0','nstvout = 0','nstfout = 0']
 if restrained:lines+=['define = -DPOSRES -DPOSRES_FC='+('100' if phase=='npt_soft' else '1000'),'refcoord-scaling = com']
 if not em:
  lines+=[f'ld-seed = {seed}','tcoupl = V-rescale','tc-grps = System','tau-t = 1.0',f'ref-t = {temp}','continuation = '+('no' if nvt else 'yes'),'gen-vel = '+('yes' if nvt else 'no')]
  if nvt:lines +=['gen-temp = 50',f'gen-seed = {seed}','annealing = single','annealing-npoints = 2','annealing-time = 0 100',f'annealing-temp = 50 {temp}']
  lines+=['pcoupl = '+('no' if nvt else 'Parrinello-Rahman' if phase=='production' else 'C-rescale')]
  if not nvt:lines+=['pcoupltype = semiisotropic','tau-p = 5.0','ref-p = 1.0 1.0','compressibility = 4.5e-5 4.5e-5']
 return '\n'.join(lines)+'\n'

def check_completion(folder,phase,recipe):
 log=(folder/(phase+'.log')).read_text(errors='replace')
 if phase=='em':
  if not re.search(r'converged to Fmax\s*<',log,re.I):raise RuntimeError('Minimization did not meet Fmax convergence criteria; equilibration is blocked')
 else:
  expected=int(re.search(r'^nsteps\s*=\s*(\d+)',recipe,re.M).group(1))
  steps=re.findall(r'^\s*Step\s+Time\s*\n\s*(\d+)\s+[\d.eE+-]+',log,re.M)
  if not steps or int(steps[-1])<expected:raise RuntimeError('Simulation ended before the planned step count; checkpoint retained for resume')
 if not (folder/(phase+'.gro')).is_file():raise RuntimeError('Final structure missing')
 if phase=='production' and not (folder/'production.xtc').is_file():raise RuntimeError('Production trajectory missing')
 if phase=='production' and ('Finished mdrun' not in log or int(steps[-1])!=expected):
  raise RuntimeError('Production log did not confirm the planned final step and Finished mdrun')


def checkpoint_probe(folder,c,meta):
 """Independent 20 ps test after equilibration; production is not interrupted."""
 import shutil
 probe=folder/'checkpoint_acceptance';probe.mkdir(exist_ok=True)
 evidence=probe/'acceptance.json'
 if evidence.exists():
  rec=w.read(evidence)
  if rec.get('status')=='passed' and all(w.digest(probe/n)==v for n,v in rec['files'].items()):return rec
  raise ValueError('Existing checkpoint acceptance evidence is inconsistent')
 gmx=c['gmx'];recipe=mdp('production',meta['parameters'],c['seed'])
 recipe=re.sub(r'^nsteps = \d+', 'nsteps = 10000',recipe,flags=re.M)
 (probe/'probe.mdp').write_text(recipe)
 if not (probe/'probe.tpr').exists():
  execute([gmx,'grompp','-f','probe.mdp','-c','../npt_soft.gro','-t','../npt_soft.cpt','-p','../system.top','-n','../index.ndx','-o','probe.tpr'],probe)
 args=[gmx,'mdrun','-deffnm','probe','-ntmpi','1','-ntomp',str(int(os.environ.get('YUANHE_MD_THREADS','12'))),'-nb','gpu','-pme','gpu','-bonded','gpu','-cpt','1']
 def saved_step(path):
  if not path.is_file():return None
  stat=path.stat()
  return checkpoint_step(gmx,path,(stat.st_dev,stat.st_ino,stat.st_size,stat.st_mtime_ns,stat.st_ctime_ns))
 def run_probe(extra):
  if recovery.supervised(args+extra,probe,c,'probe','probe.tpr',pass_fds=w.lease_fds()):
   raise RuntimeError('Checkpoint acceptance probe failed; inspect retained probe outputs')
 step=saved_step(probe/'probe.cpt')
 if step is None and ((probe/'probe.cpt').exists() or (probe/'probe.log').exists()):
  raise ValueError('Interrupted checkpoint acceptance probe has no readable checkpoint')
 if not (probe/'first_checkpoint.json').exists():
  if step is None or step<5000:
   run_probe(['-nsteps','5000']+(['-cpi','probe.cpt','-append'] if step is not None else []))
   step=saved_step(probe/'probe.cpt')
  if step!=5000:raise ValueError('First checkpoint acceptance step is not 5000')
  dump=subprocess.run([gmx,'dump','-cp','probe.cpt'],cwd=probe,capture_output=True,text=True,check=True)
  (probe/'first_checkpoint.txt').write_text(dump.stdout+dump.stderr)
  if not re.search(r'step\s*=\s*5000\b',dump.stdout):raise ValueError('Unexpected first checkpoint step')
  shutil.copyfile(probe/'probe.cpt',probe/'step5000.cpt')
  w.atomic(probe/'first_checkpoint.json',{'step':5000,'sha256':w.digest(probe/'step5000.cpt'),'tpr_sha256':w.digest(probe/'probe.tpr')})
 first=w.read(probe/'first_checkpoint.json')
 if w.digest(probe/'probe.tpr')!=first['tpr_sha256'] or w.digest(probe/'step5000.cpt')!=first['sha256']:raise ValueError('Frozen checkpoint probe input changed')
 if step is None or step<5000 or step>10000:raise ValueError('Probe checkpoint lies outside its continuation interval')
 if step<10000:run_probe(['-cpi','probe.cpt','-append'])
 check_completion(probe,'probe',recipe)
 log=(probe/'probe.log').read_text(errors='replace')
 if re.search(r'LINCS WARNING|Fatal error',log):raise ValueError('Checkpoint test has constraint warnings')
 rec={'status':'passed','scope':'independent 20 ps checkpoint continuity test; not production or biological validation','first_step':5000,'planned_final_step':10000,'production_trajectory_interrupted':False,'files':{n:w.digest(probe/n) for n in ['probe.tpr','probe.cpt','probe.log','probe.gro','probe.edr','probe.xtc','first_checkpoint.json','step5000.cpt']}}
 w.atomic(evidence,rec);return rec

def finished_log(folder,phase):
 return log_progress(folder,phase)[1]


MEMBRANE_PHASES=('em','nvt','npt','npt_soft','production')


def log_progress(folder,phase):
    path=folder/(phase+'.log')
    if not path.is_file():
        return None,False,False
    with path.open('rb') as stream:
        stream.seek(max(0,path.stat().st_size-262144))
        tail=stream.read().decode(errors='replace')
    rows=list(re.finditer(r'^\s*Step\s+Time\s*\n\s*(\d+)\s+[\d.eE+-]+',tail,re.M))
    last=rows[-1] if rows else None
    finished=tail.rfind('Finished mdrun')>max(tail.rfind('Started mdrun'), last.start() if last else -1)
    return int(last[1]) if last else None,finished,bool(re.search(r'converged to Fmax\s*<',tail,re.I))


@functools.lru_cache(maxsize=256)
def checkpoint_step(gmx,path,stamp):
    # Only the step is retained in memory. A successful full dump also detects a
    # truncated state whose initial metadata still looks readable.
    with tempfile.TemporaryFile() as result:
        proc=subprocess.run([gmx,'dump','-cp',str(path)],stdout=result,stderr=subprocess.DEVNULL,timeout=120)
        result.seek(0)
        match=re.search(rb'^\s*step\s*=\s*(\d+)\s*$',result.read(65536),re.M)
        return int(match[1]) if proc.returncode==0 and match else None


def phase_resume_status(folder,gmx=None):
    """Inspect the next unfinished phase without writing or acquiring a GPU."""
    folder=Path(folder)
    phases=w.read(folder/'progress.json',{}).get('phases',{})
    phase=next((name for name in MEMBRANE_PHASES if phases.get(name,{}).get('status')!='completed'),None)
    if phase is None:
        path=folder/'production.cpt'
        recipe=folder/'production.mdp'
        target=re.search(r'^nsteps\s*=\s*(\d+)',recipe.read_text(),re.M) if recipe.is_file() else None
        final=dict(phase='production',action='completed',checkpoint=path.name if path.is_file() else None,step=None,
                   target_step=int(target[1]) if target else None,step_source=None,reason='')
        if gmx and not path.is_file():
            final.update(action='blocked',reason='Completed production checkpoint is missing')
        elif gmx and path.is_file():
            try:
                stat=path.stat()
                measured=checkpoint_step(gmx,path,(stat.st_dev,stat.st_ino,stat.st_size,stat.st_mtime_ns,stat.st_ctime_ns))
            except (OSError,subprocess.TimeoutExpired):
                measured=None
            if measured is None or final['target_step']!=measured:
                final.update(action='blocked',reason='Completed production checkpoint differs from the recorded target')
            else:
                final.update(step=measured,step_source='checkpoint',checkpoint_storage='system')
        return final
    record=phases.get(phase,{})
    recipe=folder/(phase+'.mdp')
    expected=re.search(r'^nsteps\s*=\s*(\d+)',recipe.read_text(),re.M) if recipe.is_file() else None
    goal=int(expected[1]) if expected else None
    step,finished,converged=log_progress(folder,phase)
    state=dict(phase=phase,checkpoint=None,step=step,target_step=goal,step_source='log' if step is not None else None)
    def response(action,reason=''):
        return {**state,'action':action,'reason':reason}
    def exists(ext):
        return (folder/(phase+ext)).is_file()
    if not record:
        if any(exists(ext) for ext in ('.log','.cpt','_prev.cpt','.gro','.edr','.xtc')):
            return response('blocked','Existing integration output has no matching phase record')
        return response('start')
    if record.get('status')!='running':
        return response('blocked','Unknown stored phase status')
    if not record.get('tpr_sha256') or not exists('.tpr') or not expected:
        return response('blocked','Running phase lacks its recorded TPR or MDP')
    tpr=folder/(phase+'.tpr')
    tpr_stat=tpr.stat()
    stamp=(tpr_stat.st_dev,tpr_stat.st_ino,tpr_stat.st_size,tpr_stat.st_mtime_ns,tpr_stat.st_ctime_ns)
    if _checkpoint_digest(tpr,stamp)!=record['tpr_sha256']:
        return response('blocked','Running phase TPR differs from its recorded hash')
    if phase=='em' and finished and converged and exists('.gro') and exists('.edr'):
        return response('finalize')
    local=[folder/(phase+ext) for ext in ('.cpt','_prev.cpt') if exists(ext)]
    runtime=w.read(folder/(phase+'.runtime.json'),{})
    backup=Path(runtime['backup']) if runtime.get('backup') else None
    saved={}
    marker=folder/'.md-task-id'
    if (backup and backup.name==phase and marker.is_file()
            and marker.read_text().strip()==backup.parent.name):
        try:
            saved=w.read(backup/'manifest.json',{}).get('files',{})
        except (OSError,ValueError):
            saved={}
        if saved.get(phase+'.tpr')!=record['tpr_sha256']:
            saved={}
    candidates=[(path,None) for path in local]
    for name in (phase+'.cpt',phase+'_prev.cpt'):
        if name in saved:
            candidates.extend((path,saved[name]) for path in (backup/name,backup/(name+'.previous')) if path.is_file())
    choices=[]
    for path,sha in candidates:
        try:
            stat=path.stat()
            stamp=(stat.st_dev,stat.st_ino,stat.st_size,stat.st_mtime_ns,stat.st_ctime_ns)
            if sha and _checkpoint_digest(path,stamp)!=sha:
                continue
            actual=checkpoint_step(gmx,path,stamp) if gmx else None
        except (OSError,subprocess.TimeoutExpired):
            continue
        if gmx and (actual is None or actual>goal):
            continue
        # An exact last checkpoint is completed only with matching original outputs.
        final=(finished and step==goal and exists('.gro') and exists('.edr') and exists('.xtc'))
        if actual==goal and not final:
            continue
        choices.append((actual or 0,path.parent==folder,path.name==phase+'.cpt',path,sha))
    if choices:
        actual,here,canonical,path,sha=max(choices,key=lambda entry:entry[:3])
        state.update(checkpoint=path.name if here else str(path),checkpoint_storage='system' if here else 'backup')
        if sha:
            state['checkpoint_sha256']=sha
        if gmx:
            state.update(step=actual,step_source='checkpoint')
        if finished and step==goal and exists('.gro') and exists('.edr') and exists('.xtc') and (not gmx or actual==goal):
            return response('finalize')
        if not all(exists(ext) for ext in ('.log','.edr')) or (phase!='em' and step is not None and step>0 and not exists('.xtc')):
            return response('blocked','Append requires the original phase output files')
        return response('resume')
    if record.get('runtime_record_before_engine') and not runtime and not any(exists(ext) for ext in ('.log','.cpt','_prev.cpt','.edr','.gro','.xtc')):
        return response('start')
    return response('blocked','No usable checkpoint for the recorded phase and original output')


@functools.lru_cache(maxsize=256)
def _checkpoint_digest(path,stamp):
    return w.digest(path)


def install_phase_checkpoint(folder,phase,status):
    """Preserve damaged originals and stage a verified seed for normal append/retry."""
    import shutil
    chosen=Path(status['checkpoint'])
    if not chosen.is_absolute():
        chosen=folder/chosen
    target=folder/(phase+'.cpt')
    if target==chosen:
        return target
    recovery_dir=folder/'.md-recovery'
    recovery_dir.mkdir(exist_ok=True)
    expected=status.get('checkpoint_sha256') or w.digest(chosen)
    with tempfile.TemporaryDirectory(dir=recovery_dir) as temporary:
        replacement=Path(temporary)/target.name
        shutil.copyfile(chosen,replacement)
        if w.digest(replacement)!=expected:
            raise ValueError('Checkpoint changed during recovery')
        if target.exists():
            preserved=recovery_dir/(target.name+'.'+w.digest(target))
            if not preserved.exists():
                os.link(target,preserved)
        replacement.replace(target)
    return target

def record_finished_phase(folder,meta,progress,gmx,seed,status,timeout,reconciled=False):
    from .prepared_md import audit_continuation,value
    phase=status['phase']
    record=progress['phases'][phase]
    recipe=mdp(phase,meta['parameters'],seed)
    if (folder/(phase+'.mdp')).read_text()!=recipe or record['tpr_sha256']!=w.digest(folder/(phase+'.tpr')):
        raise ValueError('Phase recovery TPR or recipe changed: '+phase)
    check_completion(folder,phase,recipe)
    names=[phase+ext for ext in ('.gro','.tpr','.mdp','.log','.edr')]
    if phase!='em':
        install_phase_checkpoint(folder,phase,status)
        steps=value(recipe,'nsteps',int)
        dt=value(recipe,'dt')
        if status['step_source']!='checkpoint' or status['step']!=steps:
            raise ValueError('Phase checkpoint has not reached the planned final step: '+phase)
        plan=dict(resume_step=0,resume_time_ps=0,dt_ps=dt,final_step=steps,final_time_ps=steps*dt)
        rows=audit_continuation(gmx,folder,[folder/(phase+'.log')],plan,value(recipe,'nstxout-compressed',int),timeout)
        names.extend((phase+'.cpt',phase+'.xtc',rows[0]['check']))
    progress['phases'][phase]={**record,'status':'completed','files':{name:w.digest(folder/name) for name in names}}
    if reconciled:
        progress['phases'][phase]['reconciled']=True
    w.atomic(folder/'progress.json',progress)

def verify_completed_cpu(folder,meta,progress,gmx,out):
 """Verify saved integration evidence on CPU; never call mdrun or grompp."""
 phases=('em','nvt','npt','npt_soft','production')
 if not all(progress.get('phases',{}).get(name,{}).get('status')=='completed' for name in phases):raise ValueError('CPU finalization requires every original phase to be completed')
 evidence={'mode':'cpu_finalization','mdrun_invoked':False,'physical_inputs_changed':False,'phases':{}}
 evidence_dir=out/('cpu_finalization_'+str(time.time_ns()));evidence_dir.mkdir(parents=True)
 for phase in phases:
  record=progress['phases'][phase];files=record.get('files',{})
  required={phase+ext for ext in ('.tpr','.mdp','.log','.gro','.edr')}
  if phase!='em':required|={phase+'.cpt',phase+'.xtc'}
  if not required.issubset(files):raise ValueError('Completed phase lacks required evidence: '+phase)
  for name,sha in files.items():
   if Path(name).name!=name or not (folder/name).is_file() or w.digest(folder/name)!=sha:raise ValueError('Saved phase artifact validation failed: '+phase)
  recipe=mdp(phase,meta['parameters'],meta['parameters'].get('replica_seed',17))
  if (folder/(phase+'.mdp')).read_text()!=recipe:raise ValueError('Saved phase protocol differs: '+phase)
  if w.digest(folder/(phase+'.tpr'))!=record.get('tpr_sha256'):raise ValueError('Saved phase TPR differs: '+phase)
  check_completion(folder,phase,recipe)
  item={'artifact_hashes_verified':True,'log_step_or_convergence_verified':True}
  if phase!='em':
   dump=subprocess.run([gmx,'dump','-cp',str(folder/(phase+'.cpt'))],capture_output=True,text=True,timeout=60,check=False)
   (evidence_dir/(phase+'.checkpoint.txt')).write_text(dump.stdout+'\n'+dump.stderr)
   if dump.returncode:raise ValueError('Checkpoint cannot be parsed: '+phase)
   found=re.search(r'^\s*step\s*=\s*(\d+)\s*$',dump.stdout,re.M)
   expected=int(re.search(r'^nsteps\s*=\s*(\d+)',recipe,re.M).group(1))
   if not found or int(found.group(1))!=expected:raise ValueError('Checkpoint step differs from frozen duration: '+phase)
   item.update(checkpoint_step=int(found.group(1)),expected_step=expected)
  evidence['phases'][phase]=item
 probe=folder/'checkpoint_acceptance';acceptance=w.read(probe/'acceptance.json',{})
 if acceptance.get('status')!='passed' or not acceptance.get('files'):raise ValueError('Independent checkpoint acceptance evidence missing')
 for name,sha in acceptance['files'].items():
  if Path(name).name!=name or not (probe/name).is_file() or w.digest(probe/name)!=sha:raise ValueError('Independent checkpoint evidence changed')
 evidence['independent_checkpoint_evidence_verified']=True;evidence['passed']=True
 w.atomic(evidence_dir/'verification.json',evidence)
 return {'path':str((evidence_dir/'verification.json').relative_to(folder.parent.parent)),'sha256':w.digest(evidence_dir/'verification.json')}

def run(d,c,p,out):
 folder=system_dir(d,p.get('system_id'));meta=w.read(folder/'system.json')
 if not meta or meta.get('status') not in {'built','completed'}:raise ValueError('System construction has not succeeded')
 if not p.get('system_reviewed'):raise ValueError('Review the membrane system and ligand correspondence')
 for name,sha in meta['files'].items():
  if w.digest(folder/name)!=sha:raise ValueError('System inputs changed; resume blocked')
 seed=meta['parameters'].get('replica_seed',c['seed'])
 if type(seed)!=int or not 1<=seed<=2147483647:raise ValueError('Invalid MD velocity seed')
 c={**c,'seed':seed}
 import shutil
 gmx=shutil.which(c['gmx']) or str(Path(c['gmx']).resolve());progress=w.read(folder/'progress.json',{'phases':{}})
 engine_sha=w.digest(gmx)
 def fingerprint_for(path):
  return hashlib.sha256(json.dumps({'files':meta['files'],'parameters':meta['parameters'],'gmx':path,'gmx_sha256':engine_sha},sort_keys=True).encode()).hexdigest()
 fingerprint=fingerprint_for(gmx)
 stored=progress.get('fingerprint',fingerprint)
 if stored!=fingerprint:
  old_paths=[progress.get('engine_path')]
  for phase in MEMBRANE_PHASES:
   runtime=w.read(folder/(phase+'.runtime.json'),{})
   if runtime.get('argv'):old_paths.append(runtime['argv'][0])
   log=folder/(phase+'.log')
   if log.is_file():
    with log.open(errors='replace') as stream:
     match=re.search(r'^Executable:\s*(.+)$',stream.read(16384),re.M)
     if match:old_paths.append(match[1].strip())
  if progress.get('engine_sha256')!=engine_sha or not any(path and fingerprint_for(path)==stored for path in old_paths):
   raise ValueError('Simulation protocol changed; resume blocked')
 progress['fingerprint']=fingerprint
 progress['engine_path']=gmx
 progress['execution_source_revision']=w.read(d/'active_source_revision.json',meta.get('source_revision'))
 progress['engine_sha256']=engine_sha
 status=phase_resume_status(folder,gmx)
 while status['action']=='finalize':
  record_finished_phase(folder,meta,progress,gmx,seed,status,recovery.timeout_seconds(c),reconciled=True)
  status=phase_resume_status(folder,gmx)
 if status['action']=='blocked':raise ValueError(status['phase']+': '+status['reason'])
 if p.get('finalize_only') or status['action']=='completed':
  meta['cpu_finalization']=verify_completed_cpu(folder,meta,progress,gmx,out)
 else:
  recovery.check_cuda(gmx)
 phases=['em','nvt','npt','npt_soft','production'];previous='system.gro'
 for phase in phases:
  record=progress['phases'].get(phase,{})
  if record.get('status')=='completed':
   for name,sha in record['files'].items():
    if w.digest(folder/name)!=sha:raise ValueError('Completed simulation artifact validation failed')
   previous=phase+'.gro';continue
  status=phase_resume_status(folder,gmx)
  if status['action'] not in {'start','resume'}:raise ValueError(phase+': '+status.get('reason',status['action']))
  if phase=='production':
   print('MD: validating independent checkpoint continuation before production',flush=True)
   checkpoint_probe(folder,c,meta)
  print('MD_PHASE: '+phase,flush=True)
  recipe=mdp(phase,meta['parameters'],c['seed']);recipe_path=folder/(phase+'.mdp')
  if recipe_path.exists() and recipe_path.read_text()!=recipe:raise ValueError('MDP changed; cannot resume')
  recipe_path.write_text(recipe)
  if not (folder/(phase+'.tpr')).exists():
   argv=[gmx,'grompp','-f',phase+'.mdp','-c',previous,'-r','system.gro','-p','system.top','-n','index.ndx','-o',phase+'.tpr']
   prior=phases[phases.index(phase)-1] if phase!='em' else None
   if phase not in ('em','nvt') and (folder/(prior+'.cpt')).exists():argv+=['-t',prior+'.cpt']
   execute(argv,folder)
  tpr_hash=w.digest(folder/(phase+'.tpr'))
  if record.get('tpr_sha256',tpr_hash)!=tpr_hash:raise ValueError('TPR validation failed')
  progress['phases'][phase]={'status':'running','tpr_sha256':tpr_hash,'runtime_record_before_engine':True};w.atomic(folder/'progress.json',progress)
  argv=[gmx,'mdrun','-deffnm',phase,'-ntmpi','1','-ntomp',str(int(os.environ.get('YUANHE_MD_THREADS','12'))),'-cpt',str(meta['parameters'].get('checkpoint_minutes',2)),'-nb','gpu','-gpu_id',str(os.environ.get('YUANHE_GPU_INDEX',meta['parameters'].get('gpu_id','0')))]
  if phase!='em':argv+=['-pme','gpu','-bonded','gpu']
  if status['action']=='resume':
   checkpoint=install_phase_checkpoint(folder,phase,status)
   argv+=['-cpi',checkpoint.name,'-append']
  if recovery.supervised(argv,folder,c,phase,phase+'.tpr',pass_fds=w.lease_fds()):
   raise RuntimeError('GROMACS phase failed: '+phase)
  status=phase_resume_status(folder,gmx)
  if status['action']!='finalize':
   raise RuntimeError(phase+' ended before verified completion; '+(status['reason'] or 'checkpoint retained for resume'))
  record_finished_phase(folder,meta,progress,gmx,seed,status,recovery.timeout_seconds(c))
  previous=phase+'.gro'
 if meta.get('protocol'):
  from yuanhe.configuration import integration_steps
  expected=integration_steps(meta['parameters']['production_ns'],2)
  actual=int(re.search(r'^nsteps\s*=\s*(\d+)',mdp('production',meta['parameters'],c['seed']),re.M).group(1))
  if actual!=expected or meta['protocol']['production_steps']!=expected:raise ValueError('Production steps differ from frozen protocol')
 if stored!=fingerprint:w.atomic(folder/'progress.json',progress)
 meta['status']='completed';w.atomic(folder/'system.json',meta)
 return {'system_id':meta['id'],'status':'completed','scientific_validation':'requires_trajectory_review'}

def energy_series(path):
 legends={};rows=[]
 for line in path.read_text().splitlines():
  match=re.match(r'@\s+s(\d+)\s+legend\s+"([^"]+)"',line)
  if match:legends[int(match.group(1))]=match.group(2)
  if not line.strip() or line.lstrip().startswith(('#','@')):continue
  values=[float(v) for v in line.split()]
  if not all(math.isfinite(v) for v in values):raise ValueError('Energy file contains nonfinite values')
  if len(values)!=len(legends)+1:raise ValueError('Energy columns do not match labels')
  rows.append({'time_ns':values[0]/1000,**{legends[i]:values[i+1] for i in sorted(legends)}})
 if not rows or not {'Temperature','Pressure','Potential'}<=set(legends.values()):raise ValueError('Temperature, pressure or potential energy record missing')
 return rows


def analyze(d,c,p,out):
 import numpy as np
 import MDAnalysis as mda
 from MDAnalysis.lib.distances import distance_array,minimize_vectors
 folder=system_dir(d,p.get('system_id'));meta=w.read(folder/'system.json',{})
 if meta.get('status')!='completed':raise ValueError('Production simulation incomplete')
 for name,sha in meta['files'].items():
  if w.digest(folder/name)!=sha:raise ValueError('Analysis input validation failed')
 progress=w.read(folder/'progress.json',{})
 for record in progress.get('phases',{}).values():
  for name,sha in record.get('files',{}).items():
   if w.digest(folder/name)!=sha:raise ValueError('Simulation output changed; analysis refused')
 dest=folder/'analysis';dest.mkdir(exist_ok=True)
 import sys
 shared=next((parent/'05_molecular_dynamics' for parent in Path(__file__).resolve().parents if (parent/'05_molecular_dynamics/modules').is_dir()),None)
 if shared is None:raise RuntimeError('Shared 05_molecular_dynamics source is required')
 sys.path.insert(0,str(shared))
 from modules.analysis.research import analyze as research_analyze
 formal=research_analyze(folder/'system.prmtop',[folder/'production.xtc'],dest/'research',alignment=meta['parameters'].get('alignment_selection','protein and backbone'))
 pb_result=None
 if meta['parameters'].get('mmpbsa',{}).get('enabled'):
  from modules.analysis.mmpbsa import run as pb_run
  pb_settings=meta['parameters']['mmpbsa']
  if not pb_settings.get('membrane'):raise ValueError('Explicit membrane system requires membrane-aware PB parameters')
  pb_result=pb_run(folder/'system.prmtop',[folder/'production.xtc'],dest/'mmpbsa',pb_settings)
 execute([c['gmx'],'trjconv','-s','production.tpr','-f','production.xtc','-o','analysis/whole.xtc','-n','index.ndx','-pbc','mol','-center'],folder,input_text='Protein\nSystem\n')
 # Preserved PDB avoids TPR-version coupling and retains construct residue IDs.
 u=mda.Universe(str(folder/'system.pdb'),str(dest/'whole.xtc'))
 if len(u.atoms)!=meta['atom_count']:raise ValueError('Trajectory/topology atom count mismatch')
 protein=u.atoms[np.array(meta['groups']['Protein'])-1];back=u.atoms[np.array(meta['groups']['Backbone'])-1];ligand=u.atoms[np.array(meta['groups']['Ligand'])-1]
 ligheavy=ligand.select_atoms('not name H*');ca=protein.select_atoms('name CA')
 if len(back)<3 or not len(ligheavy):raise ValueError('Analysis selection is empty')
 u.trajectory[0];reference=back.positions.copy();ref_center=reference.mean(0);q=reference-ref_center
 ref_lig=ligheavy.positions.copy();delta=ref_lig.mean(0)-ref_center;ref_lig+=minimize_vectors(delta[None,:],u.dimensions)[0]-delta
 stride=max(1,len(u.trajectory)//200);series=[];frames=[];aligned=[];contact={};lipid_p=u.select_atoms('resname POPE POPC DPPC DOPC POP DPP DOP and name P')
 frame_ids=sorted(set(range(0,len(u.trajectory),stride))|{len(u.trajectory)-1})
 for frame_id in frame_ids:
  ts=u.trajectory[frame_id]
  b=back.positions.copy();center=b.mean(0);P=b-center;U,S,V=np.linalg.svd(P.T@q);R=U@V
  if np.linalg.det(R)<0:U[:,-1]*=-1;R=U@V
  bx=P@R+ref_center;l=ligheavy.positions.copy();delta=l.mean(0)-center;l+=minimize_vectors(delta[None,:],ts.dimensions)[0]-delta;lx=(l-center)@R+ref_center
  cap=(ca.positions-center)@R+ref_center;aligned.append(cap)
  dist=distance_array(protein.positions,ligheavy.positions,box=ts.dimensions);touched=set(str(a.resid) for a,x in zip(protein,dist.min(axis=1)) if x<4.5)
  for r in touched:contact[r]=contact.get(r,0)+1
  thickness=None
  if len(lipid_p)>4:
   z=lipid_p.positions[:,2];mid=np.median(z);lo=z[z<mid];hi=z[z>=mid]
   if len(lo) and len(hi):thickness=float(np.median(hi)-np.median(lo))
  series.append({'time_ns':float(ts.time/1000),'backbone_rmsd_A':float(np.sqrt(np.mean(np.sum((bx-reference)**2,axis=1)))),'ligand_rmsd_A':float(np.sqrt(np.mean(np.sum((lx-ref_lig)**2,axis=1)))),'minimum_contact_A':float(dist.min()),'membrane_thickness_proxy_A':thickness})
  frames.append({'time_ns':float(ts.time/1000),'positions':np.concatenate([cap,lx]).round(3).tolist()})
 arr=np.asarray(aligned);rmsf=np.sqrt(np.mean(np.sum((arr-arr.mean(0))**2,axis=2),axis=0))
 summary={'molecule_id':meta.get('molecule_id'),'pose_id':meta.get('pose_id'),'qualification':meta['qualification'],'formal_qualification_changed':False,'production_span_ns':series[-1]['time_ns']-series[0]['time_ns'],'production_end_ns':series[-1]['time_ns'],'first_saved_frame_ns':series[0]['time_ns'],'system_id':meta['id'],'compound_id':meta['compound_id'],'sampled_frames':len(series),'trajectory_frames':len(u.trajectory),'alignment':'protein backbone least squares; ligand not independently fitted','rmsf':[{'resid':int(a.resid),'rmsf_A':float(v)} for a,v in zip(ca,rmsf)],'contact_occupancy_4_5A':{r:n/len(series) for r,n in contact.items()},'limitations':['Contact occupancy uses a 4.5 Å distance cutoff, not a hydrogen-bond definition','Membrane thickness is a phosphorus-layer separation proxy','Analysis references the first production frame; compare replicas separately'],'source_hashes':{x:w.digest(folder/x) for x in ['production.tpr','production.xtc','system.pdb']}}
 execute([c['gmx'],'energy','-f','production.edr','-o','analysis/thermodynamics.xvg'],folder,input_text='Temperature\nPressure\nPotential\nTotal-Energy\nDensity\nBox-X\nBox-Y\nBox-Z\n0\n')
 thermo=energy_series(dest/'thermodynamics.xvg')
 summary['thermodynamics']={key:{'mean':float(np.mean([r[key] for r in thermo])),'std':float(np.std([r[key] for r in thermo])),'min':min(r[key] for r in thermo),'max':max(r[key] for r in thermo)} for key in thermo[0] if key!='time_ns'}
 summary['limitations'].append('Review temperature, pressure and energy time series; finite values and means do not establish equilibration or convergence')
 summary['units']={'time':'ns','RMSD_RMSF_distance':'angstrom','Temperature':'K','Pressure':'bar','Potential':'kJ/mol','Density':'kg/m3','Box':'nm'}
 summary['checkpoint_acceptance']=w.read(folder/'checkpoint_acceptance/acceptance.json',{})
 summary['quality_observations']={'finite_trajectory':bool(np.isfinite(np.asarray([f['positions'] for f in frames])).all()),'expected_duration_ns':meta['parameters']['production_ns'],'actual_duration_ns':series[-1]['time_ns'],'constraint_warnings':bool(re.search(r'LINCS WARNING|Fatal error',(folder/'production.log').read_text(errors='replace'))),'last_backbone_rmsd_A':series[-1]['backbone_rmsd_A'],'last_ligand_rmsd_A':series[-1]['ligand_rmsd_A'],'interpretation':'Descriptive engineering checks; no activity or binding validation is inferred'}
 import csv
 for name,rows in [('trajectory_metrics',series),('thermodynamics',thermo),('residue_rmsf',summary['rmsf'])]:
  with (dest/(name+'.csv')).open('w',newline='') as f:
   writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
 for name,index in [('first',0),('last',len(u.trajectory)-1)]:
  u.trajectory[index]
  with mda.Writer(str(dest/(name+'_production.pdb')),n_atoms=len(u.atoms)) as writer:writer.write(u.atoms)
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 fig,axes=plt.subplots(3,2,figsize=(11,10),layout='constrained')
 for key,label in [('backbone_rmsd_A','Backbone'),('ligand_rmsd_A','Ligand')]:axes[0,0].plot([r['time_ns'] for r in series],[r[key] for r in series],label=label)
 axes[0,0].set(xlabel='Time (ns)',ylabel='RMSD (angstrom)');axes[0,0].legend()
 axes[0,1].plot([r['resid'] for r in summary['rmsf']],[r['rmsf_A'] for r in summary['rmsf']]);axes[0,1].set(xlabel='Residue',ylabel='CA RMSF (angstrom)')
 for ax,key,label in [(axes[1,0],'Temperature','Temperature (K)'),(axes[1,1],'Pressure','Pressure (bar)'),(axes[2,0],'Potential','Potential energy (kJ/mol)')]:
  ax.plot([r['time_ns'] for r in thermo],[r[key] for r in thermo],lw=.8);ax.set(xlabel='Time (ns)',ylabel=label)
 axes[2,1].plot([r['time_ns'] for r in series],[r['minimum_contact_A'] for r in series]);axes[2,1].set(xlabel='Time (ns)',ylabel='Minimum protein-ligand distance (angstrom)')
 fig.suptitle(meta['id']+' | Exploratory MD; qualification unchanged')
 fig.savefig(dest/'analysis_panels.png',dpi=180);fig.savefig(dest/'analysis_panels.pdf');plt.close(fig)
 w.atomic(dest/'thermodynamics.json',thermo)
 summary['last100ns']=formal
 summary['mmpbsa']=pb_result
 summary['preview_alignment']='Backbone fit for interactive preview; core statistics use last100ns.alignment_selection'
 w.atomic(dest/'summary.json',summary);w.atomic(dest/'series.json',series);w.atomic(dest/'frames.json',{'atoms':[{'chain':'REC','name':'CA','resid':int(a.resid)} for a in ca]+[{'chain':'LIG','name':a.name} for a in ligheavy],'frames':frames})
 return summary
