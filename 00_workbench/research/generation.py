"""Single-device generation leases, with explicit CPU fallback reporting."""
from contextlib import ExitStack
from .resources import detect,gpu_lease,disk_guard

def sample_reinvent(adapter,kwargs,path,cfg):
    from webui.workflow import atomic
    from yuanhe.runtime import runtime_env
    disk_guard(path,cfg)
    environment=runtime_env(kwargs['executable'],for_overlay=True)
    available=[g for g in detect(path)['gpus'] if g['allocatable']]
    if cfg['reinvent_device']!='cpu':
        for gpu in available:
            with ExitStack() as lease:
                try:lease.enter_context(gpu_lease(gpu))
                except BlockingIOError:continue
                return adapter(**kwargs,device='cuda:0',environment={**environment,'CUDA_VISIBLE_DEVICES':gpu['uuid']})
        if cfg['reinvent_device']=='cuda':raise RuntimeError('No authorized free GPU for REINVENT4')
    atomic(path/'reinvent_cpu_fallback.json',{'reason':'CPU explicitly selected or no authorized unallocated GPU','device':'cpu'})
    return adapter(**kwargs,device='cpu',environment={**environment,'CUDA_VISIBLE_DEVICES':''})

class GenerationResourceUnavailable(RuntimeError):
    pass

def sample_peptide(adapter,kwargs,path,cfg=None):
    from webui.workflow import atomic
    budget=(cfg or {}).get('peptide_gpu_memory_mib',0)
    if type(budget) is not int or budget<0:raise ValueError('Invalid Peptide2Mol GPU budget')
    def eligible(g):
        return g['allocatable'] if budget==0 else budget<g['total_mib'] and g['free_mib']>=budget+1024
    for gpu in detect(path)['gpus']:
        if not eligible(gpu):continue
        with ExitStack() as lease:
            try:lease.enter_context(gpu_lease(gpu))
            except BlockingIOError:continue
            latest=next((g for g in detect(path)['gpus'] if g['uuid']==gpu['uuid']),None)
            if latest is None or not eligible(latest):continue
            environment={'CUDA_VISIBLE_DEVICES':gpu['uuid']}
            if budget:environment['YUANHE_PEPTIDE_GPU_MEMORY_MIB']=str(budget)
            atomic(path/'peptide_gpu_allocation.json',{'device':latest,'pytorch_allocator_limit_mib':budget or None,
                'reserve_mib':1024 if budget else None,'policy':'explicit_bounded_allocation' if budget else 'idle_device',
                'scope':'PyTorch allocator limit only; other CUDA allocations and applications are not capped'})
            return adapter(**kwargs,environment=environment)
    raise GenerationResourceUnavailable('No authorized GPU with sufficient free memory for Peptide2Mol; model was not started')

def guarded_sample(adapter,kwargs,path,cfg,kind):
    """Completed batches are reused; uncertain partial sampling never silently restarts."""
    from pathlib import Path
    from webui.workflow import atomic,read,digest
    from .config import fingerprint
    out=Path(kwargs['output_dir']);ledger=path/'generation_ledger';ledger.mkdir(exist_ok=True)
    signature={k:str(v) for k,v in kwargs.items() if k!='output_dir'}
    key=fingerprint({'kind':kind,'inputs':signature});record=ledger/(key+'.json');old=read(record)
    if old and old['status']=='not_started':
        if out.exists() and any(out.iterdir()):raise RuntimeError('Unexpected output after unstarted reservation')
        old=None
    if old:
        if old['status']!='completed':raise RuntimeError('Interrupted batch reservation retained; raw-attempt accounting must be reviewed before additional sampling')
        if any(not (out/name).is_file() or digest(out/name)!=sha for name,sha in old['files'].items()):raise ValueError('Generation cache integrity failed')
        return read(out/'manifest.json')
    atomic(record,{'status':'reserved','budget':kwargs['budget'],'inputs':signature})
    try:
        result=sample_reinvent(adapter,kwargs,path,cfg) if kind=='reinvent4' else sample_peptide(adapter,kwargs,path,cfg)
    except GenerationResourceUnavailable as exc:
        atomic(record,{'status':'not_started','budget':kwargs['budget'],'inputs':signature,'reason':str(exc),'completed_attempts':0})
        raise
    if result['report']['completed']>kwargs['budget']:raise ValueError('Generator exceeded reserved raw sampling budget')
    atomic(record,{'status':'completed','budget':kwargs['budget'],'inputs':signature,
                   'files':{str(p.relative_to(out)):digest(p) for p in out.rglob('*') if p.is_file()}})
    return result
