"""UI lifecycle for local, precommitted public benchmark panels."""
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import secrets
import shutil
import signal
import subprocess
import tempfile
import threading
import time
from contextlib import contextmanager

from scientific import artifacts as a
from . import workflow

UI=Path(__file__).resolve().parents[1]
ROOT=UI.parent
INPUTS={'ligands.csv','receptor.pdb','reference.sdf','target.json','opm_reference.pdb','prepared_receptor.pdb','prepared_receptor.pdbqt','receptor_preparation.json',
        'P29274.fasta','4eiy_updated.cif','sequence_reference.json'}
PUBLIC=('id','title','target','pdb_id','split','group','count')
WORKER=UI/'scientific/blind_score.py'
FILES={'predictions.csv':('predictions','scores.csv'),'receipt.json':('receipt','receipt.json'),'evaluation.json':('report',None)}

def store():
    return Path(os.environ.get('YUANHE_BLIND_JOBS') or workflow.RUNS.parent/'blind_jobs').resolve()

def catalog():
    return Path(os.environ.get('YUANHE_BLIND_CATALOG') or UI/'public_blind').resolve()

def inside(root,relative):
    if not isinstance(relative,str) or Path(relative).is_absolute() or '..' in Path(relative).parts:raise ValueError('Invalid public catalog entry')
    path=(root/relative).resolve()
    if not path.is_relative_to(root):raise ValueError('Public catalog entry escaped its directory')
    return path

def packages():
    catalog_file=catalog()/'catalog.json'
    if not catalog_file.is_file():return {}
    rows=a.read(catalog_file)['packages'];result={}
    for row in rows:
        pid=row['id']
        if not re.fullmatch(r'[A-Za-z0-9_-]+',pid) or pid in result or row['split'] not in {'DEV','HOLDOUT1','HOLDOUT2'}:raise ValueError('Invalid public panel identity')
        if set(row['files'])!=INPUTS or not all(re.fullmatch('[0-9a-f]{64}',h) for h in [*row['files'].values(),row['labels_sha256']]):raise ValueError('Incomplete public panel checksums')
        result[pid]=row
    return result

def source():
    from yuanhe.version import identity
    revision=identity()['source']
    if not revision['verified']:raise ValueError('The public challenge requires a verified source release')
    stack=[*sorted((ROOT/'03_virtual_screening/src/zvss').rglob('*.py')),*sorted((ROOT/'03_virtual_screening/configs').rglob('*.yaml')),
           *sorted((ROOT/'02_docking/src/sbvs2/docking').rglob('*.py')),ROOT/'02_docking/src/sbvs2/hashing.py',Path(__file__).resolve()]
    hashes={str(path.relative_to(ROOT)):a.digest(path) for path in stack}
    return {'commit':revision['commit'],'verified':True,'worker_sha256':a.digest(WORKER),'protocol_sha256':a.digest(WORKER.with_name('blind_protocol.json')),
            'evaluator_sha256':a.digest(ROOT/'03_virtual_screening/src/zvss/blind_validation.py'),
            'scientific_stack_sha256':hashlib.sha256(json.dumps(hashes,sort_keys=True).encode()).hexdigest()}

def key(row,src,cat_hash,replay_id=None):
    fields=[row,src,cat_hash]
    if replay_id:
        fields.append(replay_id)
    raw=json.dumps(fields,sort_keys=True,separators=(',',':')).encode()
    return 'BL-'+hashlib.sha256(raw).hexdigest()[:24]

def disclosure(replay_id):
    return {'replay_id':replay_id,'is_replay':bool(replay_id),'previously_disclosed':bool(replay_id)}

def directory(rid):
    if not re.fullmatch(r'BL-[a-f0-9]{24}',rid):raise ValueError('Invalid public task identifier')
    folder=inside(store(),rid)
    if not (folder/'state.json').is_file():raise ValueError('Unknown public task')
    return folder

@contextmanager
def locked():
    import fcntl
    root=store();root.mkdir(parents=True,exist_ok=True)
    with (root/'.jobs.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX);yield

def state(folder):
    return a.read(folder/'state.json')

def alive(row):
    proc=workflow.process_identity(row.get('pid',0))
    return bool(row.get('process_start') and row['process_start']==proc.get('process_start') and str(WORKER) in proc.get('argv',[]) and str(directory(row['id'])/'inputs') in proc['argv'])

def refresh(folder):
    row=state(folder)
    if row['status']!='running':return row
    attempt=folder/row['attempt'];receipt=attempt/'receipt.json';scores=attempt/'scores.csv'
    if receipt.is_file() and scores.is_file():
        proof=a.read(receipt);counts=proof.get('statuses',{})
        quality=proof.get('crystal_control',{})
        measured=quality.get('status')=='measured' and all(isinstance(quality.get(k),(int,float)) and math.isfinite(quality[k]) for k in ('top1_rmsd_A','best_rmsd_A'))
        if measured and counts.get('scored',0) and not counts.get('zvss_pipeline_failed') and proof.get('artifacts',{}).get('scores.csv')==a.digest(scores) and proof['rows']==row['panel']['count']:
            row.update(status='completed',scores_sha256=a.digest(scores),receipt_sha256=a.digest(receipt),error='')
        else:row.update(status='failed',error=a.read(attempt/'worker_error.json',{}).get('error','Scoring did not produce a complete panel with a measured crystal control.'))
    elif (attempt/'worker_error.json').is_file():row.update(status='failed',error=a.read(attempt/'worker_error.json')['error'])
    elif not alive(row):row.update(status='interrupted',error='Worker stopped before it froze predictions. Resume this task.')
    else:return row
    a.atomic(folder/'state.json',row);return row

def group_rows(row):
    result={}
    for folder in store().glob('BL-*'):
        if not (folder/'state.json').is_file():continue
        item=refresh(folder)
        if (item['panel']['group'],item['source'],item['catalog_sha256'],item.get('replay_id'))==(row['panel']['group'],row['source'],row['catalog_sha256'],row.get('replay_id')):
            result[item['panel']['split']]=(folder,item)
    return result

def published(rows):
    for split in ('DEV','HOLDOUT1','HOLDOUT2'):
        if split not in rows:
            return False
        folder,item=rows[split]
        report=folder/'evaluation.json'
        if item['status']!='completed' or not item.get('evaluation_sha256') or not report.is_file() or a.digest(report)!=item['evaluation_sha256']:
            return False
    return rows['HOLDOUT1'][1]['evaluation_sha256']==rows['HOLDOUT2'][1]['evaluation_sha256']

def strategy(row):
    if row['panel']['split']=='DEV':return 'stock',None
    dev=group_rows(row).get('DEV')
    if not dev or not dev[1].get('evaluation_sha256'):return None,None
    folder,record=dev;report=folder/'evaluation.json'
    if a.digest(report)!=record['evaluation_sha256']:raise ValueError('Frozen development report changed')
    use=a.read(report)['decision']['use_revision_for_confirmation']
    if type(use) is not bool:raise ValueError('Development assessment has no frozen revision decision')
    return ('crystal_consensus_v1' if use else 'stock'),record['evaluation_sha256']

def detail(folder):
    row=refresh(folder);panel=row['panel'];rid=row['id'];status=row['status'];done=status=='completed';root=folder/row.get('attempt','not-started')
    jobs=list((root/'jobs').glob('*/result.json'));phase=status
    if status=='running':
        if (root/'zvss/runs/screen/stages/import/summary.json').is_file():
            phase='screening'
        elif (root/'jobs').is_dir():
            phase='docking'
        else:
            phase='preparing'
    refs=[]
    def artifact(name,checksum):
        return {'name':name,'kind':FILES[name][0],'sha256':checksum,'href':f'/api/blind/runs/{rid}/artifacts/{name}'}
    if done:refs.extend((artifact('predictions.csv',row['scores_sha256']),artifact('receipt.json',row['receipt_sha256'])))
    evaluation=None
    if row.get('evaluation_sha256'):
        path=folder/'evaluation.json'
        if a.digest(path)!=row['evaluation_sha256']:raise ValueError('Frozen public evaluation changed')
        result=a.read(path);item=artifact('evaluation.json',row['evaluation_sha256']);refs.append(item)
        evaluation={'status':'completed','artifacts':[item],'summary':result,'panels':result.get('panels',[])}
    test_group=group_rows(row) if done else {}
    can_eval=done and (panel['split']=='DEV' or all(k in test_group and test_group[k][1]['status']=='completed' for k in ('HOLDOUT1','HOLDOUT2')))
    policy,_=strategy(row)
    return {**{k:panel[k] for k in PUBLIC},**disclosure(row.get('replay_id')),'id':rid,'package_id':panel['id'],'status':status,'source':row['source'],'error':row.get('error',''),
        'can_create_replay':panel['split']=='DEV' and not row.get('replay_id') and published(test_group),
        'strategy':row.get('strategy') or policy,'can_start':bool(policy) and status in ('frozen','failed','cancelled','interrupted'),
        'start_reason':'' if policy else 'Evaluate this group’s development panel before starting confirmation.',
        'progress':{'total':panel['count'],'docked':len(jobs),'scored':a.read(root/'receipt.json',{}).get('statuses',{}).get('scored',0),'phase':phase},
        'scores_frozen':done,'artifacts':refs,'evaluation':evaluation,'can_evaluate':bool(can_eval and not evaluation),
        'evaluation_reason':'' if can_eval else 'Freeze all required predictions before revealing measured outcomes.'}

def overview():
    with locked():return {'packages':[{k:r[k] for k in PUBLIC} for r in packages().values()],'runs':[detail(p) for p in sorted(store().glob('BL-*')) if (p/'state.json').is_file()]}

def get(rid):
    with locked():return detail(directory(rid))

def create(package_id,replay_id=None):
    with locked():
        panel=packages().get(package_id)
        if not panel:raise ValueError('Choose an installed public panel')
        cat_hash=a.digest(catalog()/'catalog.json');src=source()
        probe={'panel':panel,'source':src,'catalog_sha256':cat_hash,'replay_id':replay_id}
        if replay_id=='new':
            if panel['split']!='DEV' or not published(group_rows({**probe,'replay_id':None})):
                raise ValueError('Publish the original development and confirmation results before creating a replication.')
            replay_id='REPLAY-'+secrets.token_hex(8)
        elif replay_id is not None:
            if not isinstance(replay_id,str) or not re.fullmatch(r'REPLAY-[a-f0-9]{16}',replay_id) or 'DEV' not in group_rows(probe):
                raise ValueError('Choose an existing replication for this source and public study.')
        rid=key(panel,src,cat_hash,replay_id);folder=store()/rid
        if not folder.exists():
            with tempfile.TemporaryDirectory(dir=store()) as tmp:
                staged=Path(tmp)/'job';inputs=staged/'inputs';inputs.mkdir(parents=True);original=inside(catalog(),panel['input_dir'])
                for name,sha in panel['files'].items():
                    dest=inputs/name;shutil.copyfile(inside(original,name),dest)
                    if a.digest(dest)!=sha:raise ValueError('Precommitted public input changed: '+name)
                with (inputs/'ligands.csv').open(encoding='utf-8-sig',newline='') as f:
                    table=csv.DictReader(f)
                    if table.fieldnames!=['blind_id','smiles']:
                        raise ValueError('Public score input schema differs')
                    ids=[row['blind_id'] for row in table]
                    if not ids or len(ids)!=panel['count'] or len(set(ids))!=len(ids) or any(not re.fullmatch('[a-zA-Z0-9_-]{1,96}',i or '') for i in ids):
                        raise ValueError('Public panel count or identifiers differ')
                a.atomic(staged/'state.json',{'id':rid,'status':'frozen','panel':panel,'source':src,'catalog_sha256':cat_hash,'replay_id':replay_id,'created':time.time()});staged.rename(folder)
        return detail(folder)

def runtime():
    from yuanhe.runtime import runtime_env
    exe=workflow.defaults()['screen_python'];return exe,runtime_env(exe,for_overlay=True)

def start(rid):
    with locked():
        folder=directory(rid);row=refresh(folder)
        if row['status'] in ('running','completed'):return detail(folder)
        if source()!=row['source']:raise ValueError('Execution source changed. Freeze a new public task.')
        policy,dev_sha=strategy(row)
        if policy is None:raise ValueError('Evaluate the development panel before starting confirmation.')
        if row.get('strategy') and (row['strategy'],row.get('development_sha256'))!=(policy,dev_sha):raise ValueError('Frozen development decision changed')
        for file,sha in row['panel']['files'].items():
            if a.digest(folder/'inputs'/file)!=sha:raise ValueError('Frozen blind input changed: '+file)
        name='attempt-'+str(time.time_ns());exe,env=runtime();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
        cpu_count=len(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else os.cpu_count() or 1
        workers=min(a.read(WORKER.with_name('blind_protocol.json'))['vina']['concurrent_ligands'],max(1,cpu_count//2))
        a.atomic(folder/'preregistration.json',{'study':disclosure(row.get('replay_id')),'task_id':rid,'source':row['source'],'catalog_sha256':row['catalog_sha256'],'development_sha256':dev_sha,'strategy':policy})
        with (folder/(name+'.log')).open('w') as log:
            proc=subprocess.Popen([exe,str(WORKER),str(folder/'inputs'),str(folder/name),'--workers',str(workers),'--strategy',policy],cwd=folder,env=env,
                                  stdout=log,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,start_new_session=True,close_fds=True)
        row.update(status='running',attempt=name,strategy=policy,development_sha256=dev_sha,error='',**workflow.process_identity(proc.pid));a.atomic(folder/'state.json',row)
        threading.Thread(target=proc.wait,daemon=True).start();return detail(folder)

def cancel(rid):
    with locked():
        folder=directory(rid);row=refresh(folder)
        if row['status']=='running' and alive(row):
            os.killpg(row['pid'],signal.SIGTERM);row.update(status='cancelled',error='Stopped from the workbench.');a.atomic(folder/'state.json',row)
        return detail(folder)

def download(rid,name):
    if name not in FILES:raise ValueError('Unknown public artifact')
    with locked():
        folder=directory(rid);row=refresh(folder)
        if name=='evaluation.json':path=folder/name;sha=row.get('evaluation_sha256')
        else:
            if row['status']!='completed':raise ValueError('Predictions are not frozen')
            path=folder/row['attempt']/FILES[name][1];sha=row['scores_sha256' if name=='predictions.csv' else 'receipt_sha256']
        if not sha or not path.is_file() or a.digest(path)!=sha:raise ValueError('Frozen artifact is unavailable or changed')
        return path

def evaluate(rid):
    """Reveal DEV independently, or both precommitted confirmation panels together."""
    import fcntl
    with locked():
        folder=directory(rid);row=refresh(folder)
        if row.get('evaluation_sha256'):return detail(folder)
        if source()!=row['source']:raise ValueError('Evaluation or scientific scoring source changed after freezing this panel')
        development=row['panel']['split']=='DEV';group=group_rows(row)
        needed=('DEV',) if development else ('HOLDOUT1','HOLDOUT2')
        if not all(k in group and group[k][1]['status']=='completed' for k in needed):raise ValueError('All predictions in this phase must be frozen before evaluation')
        if a.digest(catalog()/'catalog.json')!=row['catalog_sha256']:raise ValueError('Frozen catalog changed')
        members=[group[k] for k in needed];policies={(r['strategy'],r.get('development_sha256')) for _,r in members}
        if len(policies)!=1:raise ValueError('Confirmation panels have different frozen development decisions')
        specs=[]
        for panel_dir,r in members:
            panel=r['panel'];scores=panel_dir/r['attempt']/'scores.csv'
            if a.digest(scores)!=r['scores_sha256']:raise ValueError('Frozen prediction checksum changed')
            labels=inside(catalog(),panel['labels'])
            if not labels.is_relative_to((catalog()/'sealed').resolve()):raise ValueError('Public endpoint source must belong to the sealed collection')
            item={'name':panel['split'],'scores':str(scores),'scores_sha256':r['scores_sha256'],'labels':str(labels),'labels_sha256':panel['labels_sha256']}
            if r['strategy']=='crystal_consensus_v1':item['revision_column']='activity_priority_score'
            specs.append(item)
        phase='development' if development else 'confirmation'
        lock_path=store()/('.reveal-'+members[0][1]['id'])
    with lock_path.open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        with locked():
            if state(folder).get('evaluation_sha256'):return detail(folder)
        with tempfile.TemporaryDirectory(dir=store()) as temp:
            tmp=Path(temp);manifest=tmp/'manifest.json';output=tmp/'evaluation.json'
            for spec in specs:
                for field in ('scores','labels'):
                    local=spec['name']+'-'+field+'.csv';shutil.copyfile(spec[field],tmp/local);spec[field]=local
            a.atomic(manifest,{'phase':phase,'panels':specs});exe,env=runtime();env['PYTHONPATH']=str(ROOT/'03_virtual_screening/src')
            proc=subprocess.run([exe,'-m','zvss.blind_validation','--manifest',str(manifest),'--output',str(output)],cwd=tmp,env=env,
                                stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=1800,text=True)
            if proc.returncode or not output.is_file():raise ValueError('Public evaluation failed. Check the frozen predictions and precommitted endpoint hashes.')
            result=a.read(output)
            result['public_data_replay']=disclosure(row.get('replay_id'))
            if row.get('replay_id'):
                result['public_data_replay']['interpretation']='Reproducibility assessment of previously disclosed public measurements.'
            with locked():
                for panel_dir,r in members:
                    fresh=state(panel_dir)
                    if fresh.get('scores_sha256')!=r['scores_sha256']:raise ValueError('Frozen predictions changed during evaluation')
                for panel_dir,r in members:
                    a.atomic(panel_dir/'evaluation.json',result);fresh=state(panel_dir);fresh['evaluation_sha256']=a.digest(panel_dir/'evaluation.json');a.atomic(panel_dir/'state.json',fresh)
                return detail(folder)
