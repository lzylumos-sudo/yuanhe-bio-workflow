import importlib.util
from pathlib import Path
from types import SimpleNamespace
import pytest
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'02_docking/src'))
from research import generation
from research.config import resolve

ROOT=Path(__file__).resolve().parents[2]
def test_budget_configuration():
    assert resolve()['peptide_gpu_memory_mib']==0
    assert resolve({'peptide_gpu_memory_mib':4096})['peptide_gpu_memory_mib']==4096
    for value in (-1,True,1.5,'4096'):
        with pytest.raises(ValueError):resolve({'peptide_gpu_memory_mib':value})

def gpu(free):
    return {'uuid':'test-gpu','allocatable':False,'total_mib':16384,'free_mib':free}

def test_explicit_budget_rechecks_after_lock(tmp_path,monkeypatch):
    from contextlib import nullcontext
    monkeypatch.setattr(generation,'gpu_lease',lambda g:nullcontext())
    snapshots=iter([{'gpus':[gpu(7000)]},{'gpus':[gpu(4500)]}])
    monkeypatch.setattr(generation,'detect',lambda p:next(snapshots))
    calls=[]
    with pytest.raises(generation.GenerationResourceUnavailable):
        generation.sample_peptide(lambda **k:calls.append(k),{},tmp_path,{'peptide_gpu_memory_mib':4096})
    assert not calls

def test_default_idle_policy_and_explicit_cap(tmp_path,monkeypatch):
    from contextlib import nullcontext
    monkeypatch.setattr(generation,'gpu_lease',lambda g:nullcontext())
    monkeypatch.setattr(generation,'detect',lambda p:{'gpus':[gpu(7000)]})
    with pytest.raises(generation.GenerationResourceUnavailable):
        generation.sample_peptide(lambda **k:k,{},tmp_path)
    result=generation.sample_peptide(lambda **k:k,{},tmp_path,{'peptide_gpu_memory_mib':4096})
    assert result['environment']=={'CUDA_VISIBLE_DEVICES':'test-gpu','YUANHE_PEPTIDE_GPU_MEMORY_MIB':'4096'}

def test_allocator_limit_before_model_and_insufficient_memory():
    path=ROOT/'01_molecule_generation/src/adapters/cuda_budget_runner.py'
    spec=importlib.util.spec_from_file_location('budget_runner',path);module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    calls=[]
    cuda=SimpleNamespace(is_available=lambda:True,get_device_properties=lambda i:SimpleNamespace(total_memory=16*1024**3),
        mem_get_info=lambda i:(7*1024**3,16*1024**3),set_per_process_memory_fraction=lambda f,i:calls.append((f,i)))
    module.enforce(SimpleNamespace(cuda=cuda),4096)
    assert calls==[(.25,0)]
    cuda.mem_get_info=lambda i:(4*1024**3,16*1024**3)
    with pytest.raises(RuntimeError):module.enforce(SimpleNamespace(cuda=cuda),4096)
    assert len(calls)==1

def test_prelaunch_resource_failure_is_retryable_but_partial_is_not(tmp_path,monkeypatch):
    import json
    monkeypatch.setattr(generation,'detect',lambda p:{'gpus':[]})
    kwargs={'output_dir':tmp_path/'model','budget':2}
    for _ in range(2):
        with pytest.raises(generation.GenerationResourceUnavailable):
            generation.guarded_sample(lambda **k:None,kwargs,tmp_path,{},'peptide2mol')
    record=next((tmp_path/'generation_ledger').glob('*.json'))
    assert json.loads(record.read_text())['completed_attempts']==0
    kwargs['output_dir'].mkdir();(kwargs['output_dir']/'partial').write_text('preserve')
    with pytest.raises(RuntimeError,match='Unexpected output'):
        generation.guarded_sample(lambda **k:None,kwargs,tmp_path,{},'peptide2mol')


@pytest.mark.parametrize('kind',['peptide2mol','reinvent4'])
def test_adapter_blocking_error_never_restarts_or_claims_zero_attempts(tmp_path,monkeypatch,kind):
    import json
    from contextlib import contextmanager
    import yuanhe.runtime
    devices=[{**gpu(7000),'uuid':f'gpu-{i}','allocatable':True} for i in range(2)]
    monkeypatch.setattr(generation,'detect',lambda p:{'gpus':devices})
    monkeypatch.setattr(generation,'disk_guard',lambda *args:None)
    monkeypatch.setattr(yuanhe.runtime,'runtime_env',lambda *args,**kwargs:{})
    entered=[];released=[];calls=[]
    @contextmanager
    def lease(device):
        entered.append(device['uuid'])
        try:yield
        finally:released.append(device['uuid'])
    monkeypatch.setattr(generation,'gpu_lease',lease)
    def adapter(**kwargs):
        calls.append(kwargs)
        raise BlockingIOError('model output operation failed after entry')
    kwargs={'output_dir':tmp_path/'model','budget':2,'executable':sys.executable}
    cfg={'peptide_gpu_memory_mib':4096,'reinvent_device':'auto'}
    with pytest.raises(BlockingIOError,match='model output'):
        generation.guarded_sample(adapter,kwargs,tmp_path,cfg,kind)
    assert len(calls)==1
    assert entered==released==['gpu-0']
    record=json.loads(next((tmp_path/'generation_ledger').glob('*.json')).read_text())
    assert record['status']=='reserved'
    assert 'completed_attempts' not in record
    assert not (tmp_path/'reinvent_cpu_fallback.json').exists()
    with pytest.raises(RuntimeError,match='Interrupted batch reservation'):
        generation.guarded_sample(adapter,kwargs,tmp_path,cfg,kind)
    assert len(calls)==1


@pytest.mark.parametrize('kind',['peptide2mol','reinvent4'])
def test_busy_lease_still_allows_next_gpu_before_adapter_entry(tmp_path,monkeypatch,kind):
    from contextlib import contextmanager
    import yuanhe.runtime
    devices=[{**gpu(7000),'uuid':f'gpu-{i}','allocatable':True} for i in range(2)]
    monkeypatch.setattr(generation,'detect',lambda p:{'gpus':devices})
    monkeypatch.setattr(generation,'disk_guard',lambda *args:None)
    monkeypatch.setattr(yuanhe.runtime,'runtime_env',lambda *args,**kwargs:{})
    @contextmanager
    def lease(device):
        if device['uuid']=='gpu-0':raise BlockingIOError('GPU lease occupied')
        yield
    monkeypatch.setattr(generation,'gpu_lease',lease)
    calls=[]
    def adapter(**kwargs):calls.append(kwargs);return kwargs
    cfg={'peptide_gpu_memory_mib':4096,'reinvent_device':'auto'}
    sampler=generation.sample_peptide if kind=='peptide2mol' else generation.sample_reinvent
    result=sampler(adapter,{'executable':sys.executable},tmp_path,cfg)
    assert len(calls)==1
    assert result['environment']['CUDA_VISIBLE_DEVICES']=='gpu-1'
