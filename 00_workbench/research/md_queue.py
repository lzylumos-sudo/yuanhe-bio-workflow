"""Two independent membrane jobs. Existing scientific engine and checkpoints are unchanged."""
import concurrent.futures,os,queue,shutil,subprocess,sys,threading,time
from contextlib import ExitStack
from pathlib import Path
from .resources import detect,disk_guard,gpu_lease

def gpu_admission_policy(rc):
    minimum=rc.get('md_gpu_min_free_mib',0)
    if type(minimum) is not int or minimum<0:
        raise ValueError('md_gpu_min_free_mib must be a nonnegative integer')
    if minimum and rc['md_concurrency']!=1:
        raise ValueError('Explicit shared GPU admission requires md_concurrency=1')
    return {'mode':'explicit_shared_free_memory' if minimum else 'idle_device',
            'min_free_mib':minimum,
            'scope':'Admission threshold only; not a hard GPU memory quota. Other applications are not capped or stopped.'}


def gpu_eligible(gpu,policy):
    minimum=policy['min_free_mib']
    return bool(gpu['allocatable']) if minimum==0 else minimum<gpu['total_mib'] and gpu['free_mib']>=minimum


def run(d,c,out):
    from webui import workflow as w
    rc=c['research'];ids=c.get('md_system_ids',[])
    policy=gpu_admission_policy(rc)
    if not c.get('gromacs_system_reviewed') or not ids:raise ValueError('Reviewed membrane systems required')
    if len(ids)>rc['md_limit'] or len(ids)!=len(set(ids)):raise ValueError('Invalid MD candidate count or duplicate system')
    inherited=w.read(d/'inherited_md.json',{})
    compounds=set()
    for ident in ids:
        if Path(ident).name!=ident:raise ValueError('Invalid system ID')
        source=w.run_dir(inherited[ident]['source_run']) if ident in inherited else d
        meta=w.read(source/'md_systems'/ident/'system.json',{})
        if ident in inherited and any(w.digest(source/name)!=sha for name,sha in inherited[ident]['files'].items()):raise ValueError('Inherited MD files changed')
        if not meta or meta['compound_id'] in compounds:raise ValueError('Only one trajectory per compound')
        compounds.add(meta['compound_id'])
        if meta['parameters']['production_ns']!=rc['md_production_ns']:raise ValueError('Prepared production length differs from frozen research configuration')
    disk_guard(d,rc)
    observed=detect(d)
    gpus=[g for g in observed['gpus'] if gpu_eligible(g,policy)][:rc['md_concurrency']]
    tasks=queue.Queue()
    for ident in ids:
        if ident not in inherited:tasks.put(ident)
    state={ident:{'status':'queued','target_ns':rc['md_production_ns']} for ident in ids}
    records=[inherited[ident] for ident in ids if ident in inherited];lock=threading.Lock()
    for ident in ids:
        if ident in inherited:state[ident].update(status='md_completed',completed_ns=inherited[ident]['analysis']['production_end_ns'],source_run=inherited[ident]['source_run'])
    rechecks=[]
    def persist():
        w.atomic(d/'md_queue.json',{'tasks':state,'requested_concurrency':rc['md_concurrency'],
            'available_concurrency':len(gpus),'gpu_admission_policy':policy,
            'gpu_observations':observed['gpus'],'gpu_detection_error':observed.get('gpu_detection_error'),
            'gpu_rechecks':rechecks})
    w.atomic(out/'systems.json',records)
    persist()
    if not gpus and any(ident not in inherited for ident in ids):
        raise ValueError('No authorized GPU satisfies the recorded admission policy; MD remains queued')
    package=out/'standalone_md';package.mkdir(exist_ok=True)
    for name in ('__init__.py','artifacts.py','membrane.py','md_cli.py'):
        dest=package/'scientific'/name;dest.parent.mkdir(exist_ok=True);shutil.copyfile(w.UI/'scientific'/name,dest)
    driver=package/'run.py'
    driver.write_text('import json,sys\nfrom pathlib import Path\nsys.path.insert(0,str(Path(__file__).resolve().parent))\nfrom scientific import membrane,artifacts\nr=json.loads(Path(sys.argv[1]).read_text());d=Path(r["run_dir"]);out=Path(r["response"]).parent\nmembrane.run(d,r["config"],{"system_id":r["system_id"],"system_reviewed":True},out)\na=membrane.analyze(d,r["config"],{"system_id":r["system_id"]},out)\nartifacts.atomic(Path(r["response"]),a)\n')
    def worker(gpu):
        with ExitStack() as stack:
            try:lease=stack.enter_context(gpu_lease(gpu))
            except BlockingIOError:
                with lock:
                    rechecks.append({'uuid':gpu['uuid'],'time':time.time(),'status':'lease_busy','admitted':False});persist()
                return
            while True:
                if tasks.empty():return
                snapshot=detect(d)
                latest=next((g for g in snapshot['gpus'] if g['uuid']==gpu['uuid']),None)
                admitted=latest is not None and gpu_eligible(latest,policy)
                with lock:
                    rechecks.append({'uuid':gpu['uuid'],'time':time.time(),'status':'after_lease',
                        'device':latest,'admitted':admitted,'detection_error':snapshot.get('gpu_detection_error')});persist()
                if not admitted:return
                try:ident=tasks.get_nowait()
                except queue.Empty:return
                folder=d/'md_systems'/ident
                response=package/(ident+'.result.json');request=package/(ident+'.request.json')
                try:
                    estimate=rc.get('estimated_md_gb_per_candidate')
                    disk_guard(d,rc,0 if estimate is None else float(estimate)*1024**3)
                    with lock:state[ident].update(status='running',gpu=latest['index'],gpu_uuid=gpu['uuid'],admission_observation=latest);persist()
                    w.atomic(request,{'run_dir':str(d),'config':{**c,'timeout_seconds':rc['md_task_timeout_seconds']},'system_id':ident,'response':str(response)})
                    # UUID exposes exactly one device; both GROMACS run and checkpoint probe see it as device 0.
                    with (folder/'queue.log').open('a') as log:
                        subprocess.run([sys.executable,'-I',str(driver),str(request)],check=True,
                            stdout=log,stderr=subprocess.STDOUT,pass_fds=(*w.lease_fds(),lease.fileno()),
                            env={**os.environ,'CUDA_VISIBLE_DEVICES':gpu['uuid'],'YUANHE_GPU_INDEX':'0','PYTHONPATH':''})
                    analysis=w.read(response);quality=analysis.get('quality_observations',{})
                    complete=(analysis.get('production_end_ns',0)>=rc['md_production_ns'] and quality.get('finite_trajectory') is True and not quality.get('constraint_warnings',True))
                    if not complete:raise ValueError('Production duration or trajectory quality check failed')
                    rec={'system_id':ident,'compound_id':analysis['compound_id'],'analysis':analysis,'md_completed':True,
                         'md_analysis_completed':True,'files':{str(x.relative_to(d)):w.digest(x) for x in folder.rglob('*') if x.is_file()}}
                    with lock:
                        records.append(rec);state[ident].update(status='md_completed',completed_ns=analysis['production_end_ns']);persist();w.atomic(out/'systems.json',records)
                except Exception as exc:
                    with lock:state[ident].update(status='failed',error=str(exc));persist()
                finally:tasks.task_done()
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1,len(gpus))) as pool:
        futures=[pool.submit(worker,gpu) for gpu in gpus]
        for future in futures:future.result()
    if len(records)!=len(ids):raise RuntimeError('Some MD jobs remain incomplete; checkpoints retained')
    return 0
