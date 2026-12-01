"""Local UI services. All expensive scientific work runs in isolated workers."""
from __future__ import annotations
import base64,hashlib,json,math,os,shutil,subprocess,sys,threading,time,uuid
from pathlib import Path
from . import workflow as w

def config(rid):
 d=w.run_dir(rid);c=w.read(d/'config.json')
 if c is None:raise ValueError('Run not found')
 if w.digest(d/'config.json')!=w.read(d/'run.json')['config_sha256']:raise ValueError('Configuration validation failed')
 for stage,_,_ in w.STAGES:c.update(w.read(d/'reviews'/f'{stage}.json',{}))
 return d,c

def within(d,p):
 p=(d/p).resolve()
 if not p.is_relative_to(d.resolve()) or not p.is_file():raise ValueError('Artifact missing or path outside permitted scope')
 return p

def upload(payload):
 name=Path(payload.get('name','')).name
 content=payload.get('text','');kind=payload.get('kind','structure')
 if not isinstance(content,str) or len(content.encode('utf-8'))>8*1024*1024:raise ValueError('Maximum input file size 8 MB')
 if kind=='structure':
  if not name.lower().endswith('.pdb'):raise ValueError('Structure uploads currently accept PDB; Please export PDB format')
  if not any(l.startswith('ATOM  ') for l in content.splitlines()):raise ValueError('File contains no PDB atom records')
  suffix='.pdb';key='structure';count=None
 elif kind=='candidates':
  import csv,io
  if not name.lower().endswith('.csv'):raise ValueError('External molecules require a CSV file with a smiles column')
  try:
   reader=csv.DictReader(io.StringIO(content.lstrip('\ufeff')),strict=True)
   headers=reader.fieldnames or []
   if 'smiles' not in headers or len(headers)!=len(set(headers)):raise ValueError('CSV requires one exact smiles column and unique column names')
   count=0
   for row in reader:
    count+=1
    if None in row or any(value is None for value in row.values()):raise ValueError('CSV row column count does not match its header')
    if not row['smiles'].strip():raise ValueError('CSV contains an empty smiles field')
   if not count:raise ValueError('CSV contains no molecule rows')
  except csv.Error as exc:raise ValueError('Malformed CSV: '+str(exc)) from exc
  suffix='.csv';key='imported_candidates'
 else:raise ValueError('Unknown upload kind')
 dest=w.ROOT/'inputs'/f'{uuid.uuid4().hex}{suffix}';dest.parent.mkdir(exist_ok=True)
 dest.write_text(content,encoding='utf-8')
 return {key:str(dest.relative_to(w.ROOT)),'name':name,'sha256':w.digest(dest),'rows':count,'chemistry_validated':False}

def core_seed(rid,seed_id):
 from rdkit import Chem
 d,_=config(rid);w.require(d,'peptide2mol')
 row=next((r for r in w.read(d/'peptide2mol/seeds.json',[]) if r['id']==seed_id),None)
 if not row:raise ValueError('Seed not found')
 m=Chem.SDMolSupplier(str(within(d,row['raw_sdf'])),removeHs=True)[0]
 if m is None:raise ValueError('Unreadable structure')
 return row,m

def core(rid,seed_id):
 from scientific.design_core import mapped_seed,suggestions
 from rdkit.Chem.Draw import rdMolDraw2D
 from rdkit.Chem import rdDepictor
 row,m=core_seed(rid,seed_id)
 options,no_suggestion=suggestions(mapped_seed(m),seed_id)
 rdDepictor.Compute2DCoords(m)
 draw=rdMolDraw2D.MolDraw2DSVG(800,500);draw.drawOptions().addAtomIndices=False
 for a in m.GetAtoms():a.SetProp('atomNote',str(a.GetIdx()+1))
 rdMolDraw2D.PrepareAndDrawMolecule(draw,m)
 points=[{'index':i+1,'x':draw.GetDrawCoords(i).x,'y':draw.GetDrawCoords(i).y,'element':m.GetAtomWithIdx(i).GetSymbol()} for i in range(m.GetNumAtoms())]
 draw.FinishDrawing()
 return {'svg':draw.GetDrawingText(),'atoms':points,'seed_id':seed_id,'smiles':row['smiles'],'suggestions':options,'suggestion_reason':no_suggestion}

def core_preview(rid,payload):
 from scientific.design_core import mapped_seed,preview
 seed=payload.get('seed_id');_,mol=core_seed(rid,seed)
 return preview(mapped_seed(mol),payload.get('indices'),seed)

def save_core(rid,payload):
 seed=payload.get('seed_id');result=core_preview(rid,payload)
 if not result['valid']:raise ValueError(result['reason'])
 reason=payload.get('reason')
 if not isinstance(reason,str) or not reason.strip():raise ValueError('Record the chemical rationale for preserving this core')
 return update_reviewed_core(rid,seed,{'seed_id':seed,'key_atom_indices':result['indices'],'review_reason':reason.strip()[:2000]})

def update_reviewed_core(rid,seed,selection=None):
 with w._lock:
  _,c=config(rid)
  rows=list(c.get('core_selections',[]))
  index=next((i for i,row in enumerate(rows) if row.get('seed_id')==seed),None)
  if selection is None:
   if index is None:raise ValueError('This seed has no reviewed core')
   rows.pop(index)
  elif index is None:
   limit=(c.get('research') or {}).get('core_limit')
   if limit is not None and len(rows)>=limit:raise ValueError('Reviewed core limit reached. Remove a reviewed core before adding another seed.')
   rows.append(selection)
  else:
   rows[index]=selection
  w.review(rid,'reinvent4',{'core_selections':rows})
  return {'selections':rows}

def structure(path):
 atoms=[]
 for l in path.read_text().splitlines():
  if l.startswith(('ATOM  ','HETATM')):
   atoms.append({'p':[float(l[30:38]),float(l[38:46]),float(l[46:54])],'chain':l[21:22],'resid':int(l[22:26]) if l[22:26].strip().lstrip('-').isdigit() else l[22:26].strip(),'resname':l[17:20].strip(),'name':l[12:16].strip(),'element':l[76:78].strip()})
 return atoms

def box(rid,payload):
 d,c=config(rid);w.require(d,'prepare')
 atoms=structure(d/'prepare/receptor_full.pdb')
 ids=payload.get('residues',[50,51,53,54,237,240,241,244])
 if not isinstance(ids,list) or not ids or any(type(i)!=int for i in ids):raise ValueError('Invalid residue numbers')
 region=[a for a in atoms if a['chain']==c['receptor_chain'] and a['resid'] in ids and a['element']!='H']
 if set(ids)-{a['resid'] for a in region}:raise ValueError('Some residues have no coordinates')
 padding=float(payload.get('padding',5))
 if not math.isfinite(padding) or not 1<=padding<=15:raise ValueError('Padding must be 1–15 Å')
 lo=[min(a['p'][i] for a in region) for i in range(3)];hi=[max(a['p'][i] for a in region) for i in range(3)]
 b={'center':[(lo[i]+hi[i])/2 for i in range(3)],'size':[max(14,hi[i]-lo[i]+2*padding) for i in range(3)]}
 return {'box':b,'atoms':atoms+[{**a,'role':'peptide'} for a in structure(d/'prepare/peptide_reference.pdb')],'review_required':True}

def operations(rid):
 d,c=config(rid);out=[]
 for p in sorted((d/'operations').glob('*/operation.json'),reverse=True):
  x=w.job_record(p,(rid,'operation',p.parent.name),'Service restarted; confirm the old process has stopped before resuming');x['id']=p.parent.name
  log=p.parent/'process.log'
  if log.exists():
   with log.open('rb') as f:f.seek(max(0,log.stat().st_size-20000));x['log']=f.read().decode('utf-8','replace')
  x['result']=w.read(p.parent/'result.json',{})
  if x.get('kind')=='md_build' and not x['result']:
   x['result']=w.read(p.parent/'batch.json',{})
  out.append(x)
 return out[:30]

def md_build_budget(existing,payload,limit):
 """Permit an explicit retry of failed construction without a new candidate."""
 payload={key:value for key,value in payload.items() if key not in {'rebuild_of','rebuilds_failed_systems'}}
 compound=payload.get('compound_id')
 if not compound:raise ValueError('A screening compound is required')
 if any(not x.get('compound_id') or not x.get('id') for x in existing):raise ValueError('Existing MD system identity is incomplete')
 parent=payload.get('research_compound_id') or compound
 prior=[x for x in existing if (x.get('research_compound_id') or x['compound_id'])==parent and x.get('status')!='skipped']
 if prior:
  if any(x.get('has_md_evidence') for x in prior):raise ValueError('Existing MD checkpoint, trajectory, or run evidence must use resume; rebuilding is prohibited')
  if any(x.get('status')!='failed' for x in prior):raise ValueError('Existing usable or unfinished system for this compound; resume it instead of creating a repeat')
  if payload.get('rebuild_failed') is not True or not str(payload.get('rebuild_reason','')).strip():raise ValueError('Previous construction failed. Explicitly select rebuild failed construction and record a reason; old evidence will be preserved')
  payload={**payload,'rebuilds_failed_systems':[x['id'] for x in prior],'rebuild_of':[x['id'] for x in prior],'rebuild_reason':str(payload['rebuild_reason']).strip()[:2000]}
 elif payload.get('rebuild_failed'):
  raise ValueError('No failed construction exists for this compound')
 candidates={x.get('research_compound_id') or x['compound_id'] for x in existing if x.get('status')!='skipped'}
 if parent not in candidates and len(candidates)>=limit:raise ValueError('MD candidate budget exhausted')
 return payload

def launch(rid,kind,payload):
 if kind not in {'receptor','environment','install_membrane','md_build','md_run','md_analyze','md_validation','md_extend'}:raise ValueError('Unknown operation')
 d,c=config(rid);w.verify_source(d)
 cpu_control=kind=='md_validation' and payload.get('mode')=='docking_control'
 if kind=='md_build':w.require(d,'screening')
 if c.get('research') and kind=='md_run':raise ValueError('Use the research MD stage queue to run/resume selected systems')
 if c.get('research') and kind=='md_build':
  if float(payload.get('production_ns',0))!=c['research']['md_production_ns']:raise ValueError('MD length differs from frozen research configuration')
  existing=[{**w.read(p,{}),'has_md_evidence':any(any(p.parent.glob(pattern)) for pattern in ('*.cpt','*.xtc','*.trr','*.tpr','progress.json'))} for p in (d/'md_systems').glob('*/system.json')]
  from scientific.membrane import requested_poses,previous_skips,skip_reason
  from scientific.ligand_identity import select_screening_row
  from scientific.validation import effective_candidates
  selected=requested_poses(payload)
  rows=effective_candidates(d);skips=previous_skips(d);parents=set()
  if len(selected)>1 and payload.get('rebuild_failed'):raise ValueError('Review failed rebuilds individually')
  for sel in selected:
   row=select_screening_row(rows,sel)
   parent=row.get('research_compound_id') or row['compound_id']
   if parent in parents:raise ValueError('Choose one pose per research compound')
   parents.add(parent)
   reason=skip_reason(sel,skips)
   if reason:
    if len(selected)==1:raise ValueError('Pose already skipped: '+reason)
    continue
   checked=md_build_budget(existing,{**payload,**sel,'research_compound_id':parent},c['research']['md_limit'])
   if len(selected)==1:payload=checked
  if len(selected)>1:payload={key:value for key,value in payload.items() if key not in {'rebuild_of','rebuilds_failed_systems'}}
 with w._lock:
  if kind=='receptor':w.require(d,'prepare')
  if kind.startswith('md_') and not cpu_control and not c.get('md_python'):raise ValueError('Select the membrane simulation environment in settings Python')
  lease=w.acquire_compute(rid,lane='receptor') if kind=='receptor' else w.acquire_compute(rid)
  out=None
  try:
   if kind=='md_extend':
    from scientific.research_extension import bind
    payload=bind(d,c,payload.get('system_id'),payload.get('extension_ns'))
    for item in (d/'operations').glob('*/result.json'):
     if w.read(item,{}).get('extension_id')==payload['extension_id'] and w.read(item.parent/'operation.json',{}).get('status')=='completed':
      raise ValueError('This checkpoint extension already completed')
   ident=str(time.time_ns())+'_'+uuid.uuid4().hex[:8];out=d/'operations'/ident;out.mkdir(parents=True)
   w.atomic(out/'request.json',{'kind':kind,'payload':payload,'config':c,'run_id':rid,'source_revision':w.read(d/'active_source_revision.json')})
   from .scheduling import receptor_environment
   resources=receptor_environment() if kind=='receptor' else {'OPENMM_CPU_THREADS':'12','OMP_NUM_THREADS':'12'}
   w.atomic(out/'operation.json',{'kind':kind,'status':'running','started':time.time(),
     'resource_lane':'receptor' if kind=='receptor' else 'exclusive','resources':resources})
   py=(c['chem_python'] if cpu_control else c.get('md_python') if kind.startswith('md_') else c.get('prep_python') if kind=='receptor' else c['chem_python']) or sys.executable
   log=(out/'process.log').open('w',encoding='utf-8')
   w.spawn_job(rid,'operation',ident,out/'operation.json',
     [py,str(w.UI/'studio_worker.py'),'--run-id',rid,'--operation',ident],lease,log,
     {**os.environ,'PATH':str(Path(py).parent)+os.pathsep+os.environ.get('PATH',''),**resources})
  except BaseException as e:
   lease.close()
   if out is not None:w.atomic(out/'operation.json',{**w.read(out/'operation.json',{}),'kind':kind,'status':'failed','error':str(e),'ended':time.time()})
   raise
 return {'id':ident,'kind':kind}


def apply_receptor(rid,payload):
 d,c=config(rid);op=payload.get('operation','')
 if not op or '/' in op or '\\' in op:raise ValueError('Invalid operation identifier')
 folder=d/'operations'/op
 if w.read(folder/'operation.json',{}).get('status')!='completed':raise ValueError('Receptor preparation incomplete')
 result=w.read(folder/'result.json',{})
 path=within(d,result.get('receptor',''))
 if w.digest(path)!=result['sha256']:raise ValueError('Receptor changed')
 from scientific.artifacts import peptide_geometry
 integrity=peptide_geometry(path)
 if not integrity['passed']:raise ValueError('Receptor peptide connectivity failed; prepare and review the receptor again')
 if integrity['exploratory_fragment_marker'] and not (result.get('fragmentation') or {}).get('explicitly_allowed'):raise ValueError('Artificial termini require recorded exploratory preparation evidence')
 if not payload.get('reviewed'):raise ValueError('Review protonation, residues and termini')
 values={} if c.get('research') else {k:c[k] for k in w.REVIEW_FIELDS['docking'] if k in c}
 values['docking_receptor']=str(path.relative_to(d));values['docking_box']=payload['box']
 values['receptor_review']={'sha256':result['sha256'],'pH':result['pH'],'reviewed':True,'operation':op,'fragmentation':result.get('fragmentation'),'connectivity':integrity,'sidechain_rebuild':result.get('sidechain_rebuild'),'hydrogen_geometry':result.get('hydrogen_geometry'),'hydrogen_forcefield':result.get('hydrogen_forcefield'),'added_atom_refinement':result.get('added_atom_refinement'),'meeko_check':result.get('meeko_check'),'template_initialization':result.get('template_initialization')}
 w.review(rid,'docking',values)
 return {'saved':True}

def system_summary(meta):
 meta=dict(meta);groups=meta.pop('groups',{})
 if groups:meta['group_atom_counts']={k:len(v) for k,v in groups.items()}
 if 'lipid_charge_rounding' in meta:
  rounding=meta['lipid_charge_rounding'];edits=rounding.get('edits',[])
  meta['lipid_charge_rounding']={k:v for k,v in rounding.items() if k!='edits'}
  meta['lipid_charge_rounding']['corrected_lipids']=len(edits)
  meta['lipid_charge_rounding']['max_abs_correction_e']=max((abs(e['delta_charge_e']) for e in edits),default=0)
 return meta

def md_list(rid):
 from scientific.membrane import phase_resume_status
 d,c=config(rid)
 rows=[{'id':p.parent.name,**system_summary(w.read(p)),'progress':w.read(p.parent/'progress.json',{})} for p in sorted((d/'md_systems').glob('*/system.json'))]
 for row in rows:
  if row.get('status') in {'built','completed'}:
   row['resume']=phase_resume_status(d/'md_systems'/row['id'],c.get('gmx'))
 for ident,record in w.read(d/'inherited_md.json',{}).items():
  folder,record=md_evidence_source(d,ident)
  meta=md_evidence_json(folder,'system.json',record,{})
  rows.append({'id':ident,**system_summary(meta),'reused_from':record['source_run']})
 return sorted(rows,key=lambda x:(x.get('status') not in {'built','completed'},x['id']))

def extension_jobs(rid,system_id):
 from scientific.membrane import system_dir
 d,_=config(rid);system_dir(d,system_id);jobs={}
 for path in sorted((d/'operations').glob('*/operation.json'),reverse=True):
  op=w.read(path,{})
  if op.get('kind')!='md_extend':continue
  attempt=path.parent;payload=w.read(attempt/'request.json',{}).get('payload',{})
  parent=payload.get('parent',{});ident=payload.get('extension_id')
  if not ident or ident in jobs or parent.get('system_id')!=system_id:continue
  op=w.job_record(path,(rid,'operation',attempt.name),'Extension worker is no longer running')
  status=op.get('status');error=op.get('error','')
  links=[(attempt.relative_to(d)/n).as_posix() for n in ('process.log','gpu_admission.json') if (attempt/n).is_file()]
  row={'id':ident,'operation':attempt.name,'status':status,'error':error,'parent':parent,'artifacts':links}
  if status=='completed':
   result=w.read(attempt/'result.json',{});folder=d/'md_extensions'/ident/'continuation';proof=folder/'completion.json'
   if not proof.is_file() or result.get('completion_sha256')!=w.digest(proof):
    row.update(status='blocked',error='Continuation completion evidence changed')
   else:
    record=w.read(proof);row['plan']=record['plan']
    links.extend((folder/p).relative_to(d).as_posix() for p in ['completion.json',*record['files']] if Path(p).name==p and (folder/p).is_file())
  jobs[ident]=row
 return list(jobs.values())

def membrane_preview(rid,payload):
 import numpy as np
 from rdkit import Chem
 from scientific.ligand_identity import select_screening_row
 from scientific.validation import effective_candidates
 from scientific.membrane import rotation,pose_receptor
 d,c=config(rid);w.require(d,'docking')
 center=np.asarray(payload.get('center'),dtype=float)
 if center.shape!=(3,) or not np.isfinite(center).all():raise ValueError('Invalid membrane center')
 row=select_screening_row(effective_candidates(d),payload)
 receptor,_=pose_receptor(d,c,row,payload)
 rot=rotation(payload.get('normal'));atoms=structure(receptor)
 if row and row.get('sdf'):
  mol=Chem.SDMolSupplier(str(within(d,row['sdf'])),removeHs=True)[0]
  if mol:
   atoms.extend({'p':list(mol.GetConformer().GetAtomPosition(a.GetIdx())),'chain':'LIG','name':'CA','element':a.GetSymbol()} for a in mol.GetAtoms())
 for atom in atoms:atom['p']=((np.array(atom['p'])-center)@rot.T).tolist()
 return {'atoms':atoms,'box':{'center':[0,0,0],'size':[100,100,30]},'caption':'Membrane orientation preview: wireframes represent layers around the center ±15 Å ; actual thickness depends on the selected lipid'}

def md_evidence_source(d,ident):
 from scientific.membrane import system_dir
 local=system_dir(d,ident)
 inherited=w.read(d/'inherited_md.json',{}).get(ident)
 if inherited is None:return local,None
 if (local/'system.json').exists() or inherited.get('system_id')!=ident or inherited.get('source_run')==d.name:
  raise ValueError('Ambiguous inherited system identity: '+ident)
 source=w.run_dir(inherited['source_run']);folder=system_dir(source,ident)
 if not folder.resolve().is_relative_to(source.resolve()):raise ValueError('Inherited MD system outside its source project')
 if (Path('md_systems')/ident/'system.json').as_posix() not in inherited['files']:
  raise ValueError('Inherited MD system metadata is missing')
 return folder,inherited

def md_evidence_file(folder,name,record):
 path=within(folder,name)
 if record is not None:
  rel=(Path('md_systems')/folder.name/name).as_posix()
  if record['files'].get(rel)!=w.digest(path):
   raise ValueError('Inherited MD artifact changed: '+rel)
 return path

def md_evidence_json(folder,name,record,default):
 rel=(Path('md_systems')/folder.name/name).as_posix()
 if record is not None and rel not in record['files']:return default
 if record is None and not (folder/name).is_file():return default
 return w.read(md_evidence_file(folder,name,record))

def md_data(rid,system_id):
 d,c=config(rid)
 folder,record=md_evidence_source(d,system_id)
 thermo=md_evidence_json(folder,'analysis/thermodynamics.json',record,[])
 thermo=thermo[::max(1,math.ceil(len(thermo)/2000))]
 return {'system':system_summary(md_evidence_json(folder,'system.json',record,{})),'analysis':md_evidence_json(folder,'analysis/summary.json',record,{}),'trajectory':md_evidence_json(folder,'analysis/frames.json',record,{}),'series':md_evidence_json(folder,'analysis/series.json',record,{}),'thermodynamics':thermo}

def md_structure(rid,system_id):
 d,c=config(rid);folder,record=md_evidence_source(d,system_id);meta=md_evidence_json(folder,'system.json',record,{})
 if meta.get('status') not in {'built','completed'}:raise ValueError('System has not been built successfully')
 pdb=md_evidence_file(folder,'system.pdb',record)
 if w.digest(pdb)!=meta['files']['system.pdb']:raise ValueError('System structure changed')
 protein=set(meta['groups']['Protein']);ligand=set(meta['groups']['Ligand']);atoms=[]
 for i,atom in enumerate(structure(pdb),1):
  if i in ligand and atom['element']!='H':atom['chain']='LIG';atoms.append(atom)
  elif i in protein and atom['name']=='CA':atom['role']='protein';atoms.append(atom)
  elif i not in protein and i not in ligand and atom['name']=='P':atom['role']='lipid';atoms.append(atom)
  elif atom['resname'] in {'NA','CL','Na','Cl'}:atom['role']='ion';atoms.append(atom)
 return {'atoms':atoms,'caption':'Actual built coordinates: protein CA (green), ligand heavy atoms (gold), lipid phosphorus (purple), ions (blue). Water and remaining atoms are omitted only from this preview. Full coordinates remain in system.pdb.','system_id':system_id,'source_sha256':meta['files']['system.pdb']}

def environment_save(payload):
 allowed={'chem_python','screen_python','prep_python','md_python','peptide_python','reinvent_python','reinvent_executable','pymol_python','vina','gmx'}
 if set(payload)-allowed:raise ValueError('Unknown environment setting')
 if any(not isinstance(v,str) or len(v)>2000 for v in payload.values()):raise ValueError('Invalid executable path')
 from yuanhe.runtime import validate_runtime_config
 cfg=validate_runtime_config(w.read(w.ROOT/'deployment/runtime.json',{}));cfg.update(payload);w.atomic(w.ROOT/'deployment/runtime.json',cfg)
 return {'saved':True,'note':'Used for new runs; existing runs retain frozen settings'}

# Environment diagnosis must be available even when no research task exists.
_diagnostics_lock = threading.Lock()
_diagnostics_state = {'status':'idle','checks':{}}

def diagnostics_status():
 import json
 with _diagnostics_lock:return json.loads(json.dumps(_diagnostics_state))

def diagnostics_start(payload):
 import json,threading
 from .readiness import collect
 global _diagnostics_state
 if set(payload)-{'run_id'}:raise ValueError('Unknown diagnostics setting')
 cfg=config(payload['run_id'])[1] if payload.get('run_id') else w.defaults()
 with w._lock:
  if w._active:raise ValueError('Finish or stop the active computation before diagnostics')
  with _diagnostics_lock:
   if _diagnostics_state['status']=='running':raise ValueError('Diagnostics are already running')
   lease=w.acquire_compute()
   ident=str(time.time_ns())
   report=w.ROOT/'installation_evidence'/('readiness_'+ident+'.json')
   _diagnostics_state={'id':ident,'status':'running','checks':{},'report':str(report)}
 def publish(value):
  global _diagnostics_state
  snapshot=json.loads(json.dumps({**value,'id':ident,'report':str(report)}))
  w.atomic(report,snapshot)
  with _diagnostics_lock:_diagnostics_state=snapshot
 def worker():
  try:collect(cfg,w.ROOT,ui_python=sys.executable,publish=publish)
  except Exception as exc:publish({'status':'failed','checks':diagnostics_status().get('checks',{}),'error':str(exc),'all_runtime_checks_pass':False})
  finally:lease.close()
 threading.Thread(target=worker,name='deployment-readiness',daemon=True).start()
 return {'id':ident,'status':'running','report':str(report)}

def export_run(rid,payload):
 import zipfile
 from contextlib import ExitStack
 d,_=config(rid)
 inherited=w.read(d/'inherited_md.json',{})
 owners={rid}|{entry['source_run'] for entry in inherited.values()}
 with ExitStack() as leases:
  with w._lock:
   if any(key[0] in owners for key in w._active):
    raise ValueError('Wait for the active task in this project or its inherited source to finish before exporting')
   for owner in sorted(owners):
    leases.enter_context(w.acquire_compute(owner,lane='snapshot'))
    project=w.run_dir(owner)
    for record in [*project.glob('*/stage.json'),*project.glob('operations/*/operation.json')]:
     if w.live_record(w.read(record,{}),owner):
      raise ValueError('A worker in this project or its inherited source is active')
  if w.read(d/'inherited_md.json',{})!=inherited:raise ValueError('Inherited MD sources changed during export')
  target=d/'exports'/('run_'+uuid.uuid4().hex+'.zip');target.parent.mkdir(exist_ok=True)
  staging=target.with_suffix('.partial')
  full=bool(payload.get('full'));omitted=[];manifest={};sources={}
  try:
   paths={}
   for path in sorted(d.rglob('*')):
    if not path.is_file() or path.is_symlink() or target.parent in path.parents:continue
    paths[path.relative_to(d).as_posix()]=(path,None)
   for ident in sorted(inherited):
    folder,record=md_evidence_source(d,ident)
    prefix=Path('md_systems')/ident
    archive_prefix=Path('inherited')/record['source_run']/prefix
    sources[ident]={'source_run':record['source_run'],'archive_prefix':archive_prefix.as_posix()}
    for name,expected in record['files'].items():
     path=Path(name)
     if not path.is_relative_to(prefix) or '..' in path.parts:raise ValueError('Invalid inherited MD artifact path: '+name)
     member=(archive_prefix/path.relative_to(prefix)).as_posix()
     if member in paths:raise ValueError('Duplicate archive member: '+member)
     paths[member]=(within(folder,path.relative_to(prefix)),expected)
   if 'EXPORT_MANIFEST.json' in paths:raise ValueError('Archive already contains a root export manifest')
   with zipfile.ZipFile(staging,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=3,allowZip64=True) as archive:
    for rel,(path,expected) in paths.items():
     size=path.stat().st_size
     if not full and (path.suffix.lower() in {'.xtc','.trr','.cpt','.tpr','.edr'} or size>20*1024*1024):
      actual=w.digest(path)
      omitted.append({'path':rel,'sha256':actual,'bytes':size})
     else:
      digest=hashlib.sha256()
      info=zipfile.ZipInfo.from_file(path,rel);info.compress_type=zipfile.ZIP_DEFLATED
      with path.open('rb') as source,archive.open(info,'w',force_zip64=True) as dest:
       for chunk in iter(lambda:source.read(1<<20),b''):
        digest.update(chunk);dest.write(chunk)
      actual=digest.hexdigest();manifest[rel]=actual
     if expected is not None and actual!=expected:raise ValueError('Inherited MD artifact changed: '+rel)
    release=w.read(w.ROOT/'deployment/release.json',{})
    archive.writestr('EXPORT_MANIFEST.json',json.dumps({'run_id':rid,'created':time.time(),'mode':'full' if full else 'review','files':manifest,'omitted':omitted,'inherited_sources':sources,'release':release,'note':'Review archives list omitted large files with their hashes. Inherited MD files are grouped by source project.'},ensure_ascii=False,indent=2))
   staging.replace(target)
   return {'url':f'/artifacts/{rid}/exports/{target.name}?download=1','files':len(manifest),'omitted':len(omitted),'sha256':w.digest(target)}
  finally:staging.unlink(missing_ok=True)
