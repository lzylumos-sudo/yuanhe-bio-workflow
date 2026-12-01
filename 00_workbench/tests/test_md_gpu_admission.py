"""GPU admission policy tests; subprocess execution is replaced, no MD is run."""
import sys
from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace

import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'02_docking/src'))
from research import md_queue
from research.config import resolve
from webui import workflow as w


def device(free=7000,*,uuid='gpu-0',idle=False):
    return {'index':'0' if uuid=='gpu-0' else '1','uuid':uuid,'total_mib':16384,
            'free_mib':free,'utilization':70,'allocatable':idle}


def test_resource_default_and_configuration_validation():
    assert resolve()['md_gpu_min_free_mib']==0
    assert resolve()['md_concurrency']==2
    assert resolve({'md_gpu_min_free_mib':4096,'md_concurrency':1})['md_gpu_min_free_mib']==4096
    for value in (-1,True,False,1.5,'4096',None):
        with pytest.raises(ValueError,match='md_gpu_min_free_mib'):
            resolve({'md_gpu_min_free_mib':value})
    with pytest.raises(ValueError,match='md_concurrency=1'):
        resolve({'md_gpu_min_free_mib':4096,'md_concurrency':2})


@pytest.mark.parametrize('minimum,free,idle,expected',[
    (0,15000,False,False),(0,15000,True,True),(4096,4096,False,True),
    (4096,4095,False,False),(16384,16384,True,False),(20000,24000,True,False),
])
def test_admission_boundary_and_conservative_zero(minimum,free,idle,expected):
    policy=md_queue.gpu_admission_policy({'md_gpu_min_free_mib':minimum,'md_concurrency':1})
    assert md_queue.gpu_eligible(device(free,idle=idle),policy)==expected


@pytest.fixture
def queue_case(tmp_path,monkeypatch):
    d=tmp_path/'run';out=d/'gromacs';out.mkdir(parents=True)
    rc={'md_limit':2,'md_production_ns':.01,'md_concurrency':1,
        'md_gpu_min_free_mib':4096,'md_task_timeout_seconds':60}
    c={'research':rc,'md_system_ids':['MD_a'],'gromacs_system_reviewed':True}
    for ident in ('MD_a','MD_b'):
        w.atomic(d/'md_systems'/ident/'system.json',{'status':'built','compound_id':ident,'parameters':{'production_ns':.01}})
    monkeypatch.setattr(md_queue,'disk_guard',lambda *args:None)
    monkeypatch.setattr(w,'lease_fds',lambda:())
    entered=[];released=[];calls=[]
    @contextmanager
    def lease(gpu):
        entered.append(gpu['uuid'])
        with (tmp_path/'mock-lease').open('a+') as handle:
            try:yield handle
            finally:released.append(gpu['uuid'])
    monkeypatch.setattr(md_queue,'gpu_lease',lease)
    def simulated_child(command,**kwargs):
        calls.append((command,kwargs))
        request=w.read(command[-1])
        assert entered and not released,'Lease must cover subprocess execution'
        assert kwargs['env']['CUDA_VISIBLE_DEVICES']=='gpu-0'
        assert kwargs['env']['YUANHE_GPU_INDEX']=='0'
        assert command[:2]==[sys.executable,'-I']
        assert request['config']['research']['md_production_ns']==.01
        w.atomic(Path(request['response']),{'compound_id':request['system_id'],
            'production_end_ns':.01,'quality_observations':{'finite_trajectory':True,'constraint_warnings':False}})
        return SimpleNamespace(returncode=0)
    monkeypatch.setattr(md_queue.subprocess,'run',simulated_child)
    return d,c,out,entered,released,calls


def test_explicit_shared_mode_rechecks_and_runs_candidates_serially(queue_case,monkeypatch):
    d,c,out,entered,released,calls=queue_case;c['md_system_ids']=['MD_a','MD_b']
    observations=[]
    def detect(path):
        observations.append(bool(entered))
        return {'gpus':[device(),device(uuid='gpu-1')],'gpu_detection_error':None}
    monkeypatch.setattr(md_queue,'detect',detect)
    assert md_queue.run(d,c,out)==0
    assert observations==[False,True,True]
    assert entered==released==['gpu-0'] and len(calls)==2
    state=w.read(d/'md_queue.json')
    assert state['available_concurrency']==state['requested_concurrency']==1
    assert state['gpu_admission_policy']['mode']=='explicit_shared_free_memory'
    assert 'not a hard GPU memory quota' in state['gpu_admission_policy']['scope']
    assert state['gpu_observations'][0]['free_mib']==7000
    assert len(state['gpu_rechecks'])==2 and all(r['admitted'] for r in state['gpu_rechecks'])
    assert all(t['status']=='md_completed' and t['gpu_uuid']=='gpu-0' for t in state['tasks'].values())


@pytest.mark.parametrize('later',[[],[device(3000)],[device(uuid='gpu-1')]])
def test_post_lease_memory_or_uuid_change_never_launches(queue_case,monkeypatch,later):
    d,c,out,entered,released,calls=queue_case
    snapshots=iter([{'gpus':[device()]},{'gpus':later}])
    monkeypatch.setattr(md_queue,'detect',lambda path:next(snapshots))
    with pytest.raises(RuntimeError,match='remain incomplete'):md_queue.run(d,c,out)
    assert not calls and entered==released==['gpu-0']
    state=w.read(d/'md_queue.json')
    assert state['tasks']['MD_a']['status']=='queued'
    assert state['gpu_rechecks'][-1]['admitted'] is False


def test_zero_keeps_idle_policy_and_records_no_gpu_admission(queue_case,monkeypatch):
    d,c,out,entered,released,calls=queue_case;c['research']['md_gpu_min_free_mib']=0
    monkeypatch.setattr(md_queue,'detect',lambda path:{'gpus':[device(15000)]})
    with pytest.raises(ValueError,match='MD remains queued'):md_queue.run(d,c,out)
    assert not calls and not entered
    state=w.read(d/'md_queue.json')
    assert state['gpu_admission_policy']['mode']=='idle_device'
    assert state['available_concurrency']==0
    assert state['tasks']['MD_a']['status']=='queued'


def test_occupied_uuid_lease_does_not_start_child(queue_case,monkeypatch):
    d,c,out,entered,released,calls=queue_case
    monkeypatch.setattr(md_queue,'detect',lambda path:{'gpus':[device()]})
    @contextmanager
    def occupied(gpu):
        raise BlockingIOError('lease busy')
        yield
    monkeypatch.setattr(md_queue,'gpu_lease',occupied)
    with pytest.raises(RuntimeError,match='remain incomplete'):md_queue.run(d,c,out)
    assert not calls
    assert w.read(d/'md_queue.json')['gpu_rechecks'][-1]['status']=='lease_busy'
