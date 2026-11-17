"""Conservative runtime detection and cross-process GPU leases; no preemption."""
import contextlib, csv, fcntl, os, re, shutil, stat, subprocess, tempfile
from pathlib import Path

def detect(path):
    affinity=len(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else (os.cpu_count() or 1)
    quota=None
    try:
        q,period=Path('/sys/fs/cgroup/cpu.max').read_text().split()
        if q!='max': quota=max(1,int(q)//int(period));affinity=min(affinity,quota)
    except (OSError,ValueError): pass
    memory={}
    try:
        memory={line.split(':')[0]:int(line.split()[1])*1024 for line in Path('/proc/meminfo').read_text().splitlines() if line.startswith(('MemTotal:','MemAvailable:'))}
    except OSError: pass
    for name in ('memory.max','memory.current'):
        try: memory[name]=Path('/sys/fs/cgroup/'+name).read_text().strip()
        except OSError: pass
    gpus=[];error=None
    try:
        smi=shutil.which('nvidia-smi') or ('/usr/lib/wsl/lib/nvidia-smi' if Path('/usr/lib/wsl/lib/nvidia-smi').is_file() else 'nvidia-smi')
        p=subprocess.run([smi,'--query-gpu=index,uuid,name,memory.total,memory.free,utilization.gpu,driver_version','--format=csv,noheader,nounits'],capture_output=True,text=True,timeout=10,check=True)
        allowed=os.environ.get('CUDA_VISIBLE_DEVICES',os.environ.get('NVIDIA_VISIBLE_DEVICES','all'))
        for row in csv.reader(p.stdout.splitlines()):
            index,uid,name,total,free,util,driver=map(str.strip,row)
            if allowed not in ('all',) and index not in allowed.split(',') and uid not in allowed.split(','):continue
            gpus.append({'index':index,'uuid':uid,'name':name,'total_mib':int(total),'free_mib':int(free),'utilization':int(util),'driver':driver,'allocatable':int(util)<10 and int(free)>int(total)*.8})
    except (OSError,ValueError,subprocess.SubprocessError) as exc:error=str(exc)
    physical=None
    try:
        lines=subprocess.run(['lscpu','-p=CORE,SOCKET'],capture_output=True,text=True,timeout=5,check=True).stdout.splitlines()
        physical=len({x for x in lines if x and not x.startswith('#')})
    except (OSError,subprocess.SubprocessError):pass
    return {'logical_cpus':os.cpu_count(),'physical_cores':physical,'cpu_quota':quota,'effective_cpus':affinity,
            'memory':memory,'disk_free_bytes':shutil.disk_usage(path).free,'gpus':gpus,'gpu_detection_error':error,
            'cuda_compatibility':'requires backend runtime validation','container':Path('/.dockerenv').exists(),
            'scheduler_gpu_allocation':{k:os.environ.get(k) for k in ('CUDA_VISIBLE_DEVICES','NVIDIA_VISIBLE_DEVICES','SLURM_JOB_GPUS')}}

def disk_guard(path,cfg,additional_bytes=0):
    if shutil.disk_usage(path).free < cfg['disk_reserve_gb']*1024**3+additional_bytes:
        raise RuntimeError('Insufficient free disk space; existing trajectories preserved')

@contextlib.contextmanager
def gpu_lease(gpu):
    # Administrator-scoped shared namespace; never follow per-attempt TMPDIR.
    root=Path(os.environ.get('YUANHE_GPU_LOCK_DIR','/tmp'))
    if not root.is_absolute() or root.is_symlink():raise ValueError('GPU lock directory must be an absolute real directory')
    if not root.is_dir():raise ValueError('GPU lock directory must be provisioned by the administrator')
    info=root.stat()
    if info.st_uid not in (0,os.getuid()) or (info.st_mode & stat.S_IWOTH and not info.st_mode & stat.S_ISVTX):
        raise ValueError('Unsafe GPU lock directory ownership or permissions')
    uid=gpu['uuid']
    if not isinstance(uid,str) or not re.fullmatch(r'[A-Za-z0-9_-]+',uid):raise ValueError('Invalid GPU UUID')
    path=root/('yuanhe-gpu-'+uid+'.lock')
    fd=os.open(path,os.O_CREAT|os.O_RDWR|os.O_NOFOLLOW|os.O_CLOEXEC,0o600)
    info=os.fstat(fd)
    if not stat.S_ISREG(info.st_mode) or info.st_uid!=os.getuid():
        os.close(fd);raise ValueError('Unsafe GPU lock file')
    handle=os.fdopen(fd,'a+')
    try:
        fcntl.flock(handle,fcntl.LOCK_EX|fcntl.LOCK_NB)
        yield handle
    finally:handle.close()


def md_gpu_admission_policy(rc):
    minimum=rc.get('md_gpu_min_free_mib',0)
    if type(minimum) is not int or minimum<0:
        raise ValueError('md_gpu_min_free_mib must be a nonnegative integer')
    if minimum and rc.get('md_concurrency',1)!=1:
        raise ValueError('Explicit shared GPU admission requires md_concurrency=1')
    return {'mode':'explicit_shared_free_memory' if minimum else 'idle_device','min_free_mib':minimum,
            'scope':'Admission threshold only; not a hard GPU memory quota. Other applications are not capped or stopped.'}


def md_gpu_eligible(gpu,policy):
    minimum=policy['min_free_mib']
    return bool(gpu['allocatable']) if minimum==0 else minimum<gpu['total_mib'] and gpu['free_mib']>=minimum


@contextlib.contextmanager
def md_gpu_session(path,rc,report):
    """One UUID lease with post-lock admission, inherited by all engine children."""
    from scientific.artifacts import atomic
    policy=md_gpu_admission_policy(rc);first=detect(path)
    proof={'policy':policy,'observations':first['gpus'],'detection_error':first.get('gpu_detection_error'),'rechecks':[]}
    atomic(report,proof)
    for gpu in first['gpus']:
        if not md_gpu_eligible(gpu,policy):continue
        with contextlib.ExitStack() as stack:
            try:lease=stack.enter_context(gpu_lease(gpu))
            except BlockingIOError:
                proof['rechecks'].append({'uuid':gpu['uuid'],'status':'lease_busy','admitted':False});atomic(report,proof);continue
            check=detect(path);latest=next((g for g in check['gpus'] if g['uuid']==gpu['uuid']),None)
            admitted=latest is not None and md_gpu_eligible(latest,policy)
            proof['rechecks'].append({'uuid':gpu['uuid'],'status':'after_lease','device':latest,'admitted':admitted,'detection_error':check.get('gpu_detection_error')});atomic(report,proof)
            if not admitted:continue
            keys=('CUDA_VISIBLE_DEVICES','YUANHE_GPU_INDEX','YUANHE_COMPUTE_FDS')
            old={key:os.environ.get(key) for key in keys}
            values=os.environ.get('YUANHE_COMPUTE_FDS',os.environ.get('YUANHE_COMPUTE_FD',''))
            os.environ.update(CUDA_VISIBLE_DEVICES=gpu['uuid'],YUANHE_GPU_INDEX='0',
                YUANHE_COMPUTE_FDS=','.join(filter(None,[values,str(lease.fileno())])))
            try:yield latest
            finally:
                for key,value in old.items():
                    if value is None:os.environ.pop(key,None)
                    else:os.environ[key]=value
            return
    raise ValueError('No authorized GPU satisfies the recorded MD admission policy; no GPU operation started')
