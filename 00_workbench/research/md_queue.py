"""Two independent membrane jobs. Existing scientific engine and checkpoints are unchanged."""
import concurrent.futures,os,queue,shutil,subprocess,sys,threading,time
from contextlib import ExitStack
from pathlib import Path
from .resources import detect,disk_guard,gpu_lease,md_gpu_admission_policy as gpu_admission_policy,md_gpu_eligible as gpu_eligible

PHASES=('em','nvt','npt','npt_soft','production')

def phase_records_complete(folder,gmx=None):
    """Routing hint only; the child revalidates hashes, steps and checkpoints."""
    from webui import workflow as w
    phases=w.read(folder/'progress.json',{}).get('phases',{})
    if not all(phases.get(name,{}).get('status')=='completed' and phases[name].get('files') for name in PHASES[:-1]):return False
    production=phases.get('production',{})
    if production.get('status')=='completed':return bool(production.get('files'))
    from scientific.membrane import phase_resume_status
    return production.get('status')=='running' and phase_resume_status(folder,gmx)['action']=='finalize'

def copy_runtime_package(package):
    """Keep runtime imports aligned with the official standalone MD package."""
    from webui import workflow as w
    files={Path('scientific')/name:w.UI/'scientific'/name for name in ('__init__.py','artifacts.py','membrane.py','md_cli.py','md_recovery.py','ligand_identity.py','prepared_md.py')}
    files.update({Path('yuanhe')/src.name:src for src in (w.UI/'yuanhe').glob('*.py')})
    for name in ('VERSION','configs/module_registry.yaml','configs/protocol_registry.yaml'):
        files[Path(name)]=w.ROOT/name
    files.update({Path('configs/schemas')/src.name:src for src in (w.ROOT/'configs/schemas').glob('*.json')})
    for src in (w.ROOT/'05_molecular_dynamics'/'modules').rglob('*.py'):
        files[src.relative_to(w.ROOT)]=src
    digests={str(name):w.digest(src) for name,src in files.items()}
    if any((package/name).exists() and w.digest(package/name)!=digest for name,digest in digests.items()):
        import hashlib,json
        version=hashlib.sha256(json.dumps(digests,sort_keys=True).encode()).hexdigest()[:16]
        package=package.parent/('standalone_md_'+version)
    for name,src in files.items():
        target=package/name;target.parent.mkdir(parents=True,exist_ok=True)
        if target.exists() and w.digest(target)!=w.digest(src):raise ValueError('Standalone MD dependency changed: '+str(name))
        if not target.exists():shutil.copyfile(src,target)
    w.atomic(package/'SOURCE_FILES.json',digests)
    return package

def validate_selection(d,c,ids,verify_inherited=False,skipped=None):
    from webui import workflow as w
    rc=c.get('research') or {}
    if not isinstance(ids,list) or not ids or any(not isinstance(i,str) or not i or Path(i).name!=i or i in ('.','..') for i in ids):
        raise ValueError('Choose built membrane systems for the queue')
    if len(ids)!=len(set(ids)):raise ValueError('Invalid MD candidate count or duplicate system')
    inherited=w.read(d/'inherited_md.json',{})
    compounds=set()
    for ident in ids:
        source=w.run_dir(inherited[ident]['source_run']) if ident in inherited else d
        meta=w.read(source/'md_systems'/ident/'system.json',{})
        if skipped is not None and meta.get('status')=='skipped' and ident not in inherited:
            skipped[ident]={'status':'skipped','reason':meta.get('error') or 'Candidate skipped during construction'}
            continue
        if meta.get('status') not in {'built','completed'}:raise ValueError('System is not ready for the queue: '+ident)
        if verify_inherited and ident in inherited and any(w.digest(source/name)!=sha for name,sha in inherited[ident]['files'].items()):raise ValueError('Inherited MD files changed')
        parent=meta.get('research_compound_id') or meta['compound_id']
        if rc and parent in compounds:raise ValueError('Only one trajectory per compound')
        compounds.add(parent)
        if rc and meta['parameters']['production_ns']!=rc['md_production_ns']:raise ValueError('Prepared production length differs from frozen research configuration')
    if len(ids)-len(skipped or {})>rc.get('md_limit',len(ids)):raise ValueError('Invalid MD candidate count or duplicate system')
    return inherited

def run(d,c,out):
    from webui import workflow as w
    rc=c['research'];ids=c.get('md_system_ids',[])
    policy=gpu_admission_policy(rc)
    if not c.get('gromacs_system_reviewed'):raise ValueError('Reviewed membrane systems required')
    skipped={}
    inherited=validate_selection(d,c,ids,verify_inherited=True,skipped=skipped)
    ids=[ident for ident in ids if ident not in skipped]
    disk_guard(d,rc)
    observed=detect(d)
    gpus=[g for g in observed['gpus'] if gpu_eligible(g,policy)][:rc['md_concurrency']]
    cpu_ready=[ident for ident in ids if ident not in inherited and phase_records_complete(d/'md_systems'/ident,c.get('gmx'))]
    tasks=queue.Queue()
    for ident in ids:
        if ident not in inherited and ident not in cpu_ready:tasks.put(ident)
    state={ident:{'status':'queued','target_ns':rc['md_production_ns']} for ident in ids}
    state.update(skipped)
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
    if not ids:raise ValueError('All selected membrane systems were skipped; choose another built system')
    package=out/'standalone_md';package.mkdir(exist_ok=True)
    package=copy_runtime_package(package)
    driver=package/'run.py'
    driver.write_text('import json,sys\nfrom pathlib import Path\nsys.path.insert(0,str(Path(__file__).resolve().parent))\nfrom scientific import membrane,artifacts\nr=json.loads(Path(sys.argv[1]).read_text());d=Path(r["run_dir"]);out=Path(r["response"]).parent\nmembrane.run(d,r["config"],{"system_id":r["system_id"],"system_reviewed":True,"finalize_only":r.get("finalize_only",False)},out)\na=membrane.analyze(d,r["config"],{"system_id":r["system_id"]},out)\nartifacts.atomic(Path(r["response"]),a)\n')
    # Completed numerical phases need only CPU evidence checks and analysis.
    # finalize_only is authoritative in the child: incomplete/tampered files
    # fail, and the child never falls back to launching dynamics.
    for ident in cpu_ready:
        folder=d/'md_systems'/ident
        response=package/(ident+'.result.json');request=package/(ident+'.request.json')
        state[ident].update(status='finalizing_cpu',gpu_required=False);persist()
        try:
            w.atomic(request,{'run_dir':str(d),'config':{**c,'timeout_seconds':rc['md_task_timeout_seconds']},'system_id':ident,'response':str(response),'finalize_only':True})
            with (folder/'queue.log').open('a') as log:
                subprocess.run([sys.executable,'-I',str(driver),str(request)],check=True,
                    stdout=log,stderr=subprocess.STDOUT,pass_fds=w.lease_fds(),
                    env={**os.environ,'CUDA_VISIBLE_DEVICES':'','PYTHONPATH':''})
            analysis=w.read(response);quality=analysis.get('quality_observations',{})
            if not (analysis.get('production_end_ns',0)>=rc['md_production_ns'] and quality.get('finite_trajectory') is True and not quality.get('constraint_warnings',True)):
                raise ValueError('Saved production duration or trajectory quality check failed')
            records.append({'system_id':ident,'compound_id':analysis['compound_id'],'analysis':analysis,'md_completed':True,'md_analysis_completed':True,'cpu_finalization':True,'files':{str(x.relative_to(d)):w.digest(x) for x in folder.rglob('*') if x.is_file()}})
            state[ident].update(status='md_completed',completed_ns=analysis['production_end_ns'],cpu_finalization=True)
            w.atomic(out/'systems.json',records)
        except Exception as exc:state[ident].update(status='finalization_failed',integration_recorded=True,error=str(exc))
        persist()
    if not gpus and not tasks.empty():
        raise ValueError('No authorized GPU satisfies the recorded admission policy; MD remains queued')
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
                    with lock:
                        integrated=phase_records_complete(folder,c.get('gmx'))
                        state[ident].update(status='finalization_failed' if integrated else 'failed',integration_recorded=integrated,error=str(exc));persist()
                finally:tasks.task_done()
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1,len(gpus))) as pool:
        futures=[pool.submit(worker,gpu) for gpu in gpus] if not tasks.empty() else []
        for future in futures:future.result()
    if len(records)!=len(ids):raise RuntimeError('Some MD jobs remain incomplete; checkpoints retained')
    return 0
