"""All engine calls are replaced. Exercise real resource wrappers and dispatch paths."""
import os,sys
from pathlib import Path
from contextlib import contextmanager
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import resources
from webui import workflow as w,module_jobs

def gpu(free=7000):return {'uuid':'GPU-test','index':'0','total_mib':16000,'free_mib':free,'utilization':60,'allocatable':False}

@pytest.mark.parametrize('free,passes',[(7000,True),(3000,False)])
def test_shared_session_rechecks_uuid_and_restores_environment(tmp_path,monkeypatch,free,passes):
    snapshots=iter([{'gpus':[gpu()]},{'gpus':[gpu(free)]}]);events=[]
    monkeypatch.setattr(resources,'detect',lambda p:next(snapshots))
    @contextmanager
    def lease(device):
        events.append('enter')
        with (tmp_path/'lease').open('a+') as handle:
            try:yield handle
            finally:events.append('exit')
    monkeypatch.setattr(resources,'gpu_lease',lease)
    monkeypatch.setenv('CUDA_VISIBLE_DEVICES','original')
    def operation():
        with resources.md_gpu_session(tmp_path,{'md_gpu_min_free_mib':4096,'md_concurrency':1},tmp_path/'admission.json'):
            assert os.environ['CUDA_VISIBLE_DEVICES']=='GPU-test'
            assert os.environ['YUANHE_GPU_INDEX']=='0'
            assert w.lease_fds()
            events.append('operation')
    if passes:operation()
    else:
        with pytest.raises(ValueError,match='No authorized GPU'):operation()
    assert events==(['enter','operation','exit'] if passes else ['enter','exit'])
    assert os.environ['CUDA_VISIBLE_DEVICES']=='original'
    assert w.read(tmp_path/'admission.json')['rechecks'][-1]['admitted']==passes


@pytest.fixture
def admission(monkeypatch):
    calls=[];active=[]
    @contextmanager
    def session(path,rc,report):
        calls.append(rc);active.append(True)
        try:yield gpu()
        finally:active.pop()
    monkeypatch.setattr(resources,'md_gpu_session',session)
    monkeypatch.setattr(resources,'disk_guard',lambda *args:None)
    return calls,active


@pytest.mark.parametrize('kind',['md_build','md_run'])
def test_studio_worker_uses_shared_admission_for_build_and_run(tmp_path,monkeypatch,admission,kind):
    import studio_worker
    from scientific import membrane
    calls,active=admission;d=tmp_path/'run';out=d/'operations/123';out.mkdir(parents=True)
    monkeypatch.setattr(w,'run_dir',lambda rid:d)
    w.atomic(out/'request.json',{'kind':kind,'payload':{},'config':{'research':{'md_gpu_min_free_mib':4096,'md_concurrency':1}}})
    w.atomic(out/'operation.json',{'status':'running'})
    def execute(*args):assert active;return {'status':'mocked_only'}
    monkeypatch.setattr(membrane,'build' if kind=='md_build' else 'run',execute)
    monkeypatch.setattr(sys,'argv',['studio_worker','--run-id','run','--operation','123'])
    assert studio_worker.main()==0
    assert calls==[{'md_gpu_min_free_mib':4096,'md_concurrency':1}]
    assert w.read(out/'operation.json')['status']=='completed'


@pytest.mark.parametrize('kind,action,device,expected',[('md','build','gpu',1),('md','run','gpu',1),('md','analyze','gpu',0),('md_tpr','run','gpu',1),('md_tpr','run','cpu',0)])
def test_independent_worker_holds_lease_for_gpu_actions(tmp_path,monkeypatch,admission,kind,action,device,expected):
    import module_worker
    from scientific import module_adapters,worker_processes
    calls,active=admission;d=tmp_path/'job';out=d/'operations/123';out.mkdir(parents=True)
    req={'module':kind,'config':{'md_task_timeout_seconds':5184000},'parameters':{'device':device,'md_gpu_min_free_mib':4096}}
    monkeypatch.setattr(module_jobs,'verified',lambda rid:(d,req))
    monkeypatch.setattr(w,'source_snapshot',lambda:{})
    w.atomic(d/'source.json',{});w.atomic(out/'operation.json',{'status':'running','action':action})
    monkeypatch.setattr(worker_processes,'install',lambda:None)
    monkeypatch.setattr(worker_processes,'descendants',lambda pid:[])
    monkeypatch.setattr(worker_processes,'stop_children',lambda pids:None)
    def execute(*args):assert bool(active)==bool(expected);return {'mocked_only':True}
    monkeypatch.setattr(module_adapters,'execute',execute)
    monkeypatch.setattr(sys,'argv',['module_worker','--run-id','job','--operation','123'])
    assert module_worker.main()==0 and len(calls)==expected


@pytest.mark.parametrize('completed',[False,True])
def test_legacy_stage_preserves_idle_default_and_holds_lease(tmp_path,monkeypatch,admission,completed):
    import md_stage
    from research import md_queue
    calls,active=admission;d=tmp_path/'run';(d/'gromacs').mkdir(parents=True)
    ident='MD_test'
    monkeypatch.setattr(md_stage,'config',lambda rid:(d,{'gromacs_system_reviewed':True,'md_system_ids':[ident]}))
    monkeypatch.setattr(md_queue,'phase_records_complete',lambda folder,gmx:completed)
    def engine(argv,**kwargs):
        assert bool(active)==(not completed)
        request=w.read(Path(argv[-1]))
        assert request['finalize_only']==completed
        if completed:assert kwargs['env']['CUDA_VISIBLE_DEVICES']==''
        w.atomic(Path(request['response']),{'compound_id':'sample'})
    monkeypatch.setattr(md_stage.subprocess,'run',engine)
    monkeypatch.setattr(sys,'argv',['md_stage','--run-id','run','--output',str(d/'gromacs')])
    assert md_stage.main()==0
    assert calls==([] if completed else [{'md_concurrency':1,'md_gpu_min_free_mib':0}])


@pytest.mark.parametrize('kind',['md','md_tpr'])
def test_independent_resource_threshold_is_visible_configurable_and_strict(kind):
    fields=module_jobs.spec(kind)['fields'];config={f['key']:f['default'] for f in fields}
    for key in ('review_reason','orientation_source'):
        if key in config:config[key]='Synthetic configuration regression'
    assert config['md_gpu_min_free_mib']==0
    config['md_gpu_min_free_mib']=4096
    assert module_jobs.parameters(kind,config)['md_gpu_min_free_mib']==4096
    for invalid in (-1,True,1.5):
        with pytest.raises(ValueError):module_jobs.parameters(kind,{**config,'md_gpu_min_free_mib':invalid})
