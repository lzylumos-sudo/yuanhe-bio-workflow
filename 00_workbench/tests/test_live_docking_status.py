import pytest
import threading

from webui import workflow as w


def test_stage_poll_during_spawn_waits_for_published_process_identity(tmp_path,monkeypatch):
    record=tmp_path/'stage.json'
    key=('test','stage','prepare')
    w.atomic(record,{'status':'running'})
    started=threading.Event()
    lock=threading.RLock()
    class ObservableLock:
        def __enter__(self):
            started.set();lock.acquire()
        def __exit__(self,*args):
            lock.release()
    monkeypatch.setattr(w,'_lock',ObservableLock())
    result=[]
    runner=threading.Thread(target=lambda:result.append(w.job_record(record,key,'worker gone')))
    with lock:
        runner.start()
        assert started.wait(2)
        monkeypatch.setitem(w._active,key,object())
        w.atomic(record,{'status':'running','pid':12345})
    runner.join(2)
    assert result==[{'status':'running','pid':12345}]
    monkeypatch.delitem(w._active,key)
    assert w.job_record(record,key,'worker gone')['status']=='interrupted'


def test_legacy_import_only_run_shows_actual_stages_after_source_is_used(tmp_path):
    cfg={'imported_candidates':'input.csv','predocking':{'enabled':True}}
    w.atomic(tmp_path/'config.json',cfg)
    assert len(w.run_stages(tmp_path,cfg))==8
    w.atomic(tmp_path/'risk/stage.json',{'status':'completed'})
    assert [key for key,_,_ in w.run_stages(tmp_path,cfg)]==['prepare','risk','availability','docking','screening','gromacs']
    w.atomic(tmp_path/'peptide2mol/stage.json',{'status':'completed'})
    assert len(w.run_stages(tmp_path,cfg))==8


@pytest.mark.parametrize('progress,expected_phase',[
    ({'input':8,'processed':3,'successful':2,'phase':'refine'},'refine'),
    ({'input':8,'processed':3,'successful':2,'failed':1},None),
])
def test_read_live_docking_stage(tmp_path,monkeypatch,progress,expected_phase):
    monkeypatch.setattr(w,'RUNS',tmp_path)
    rid='live-docking'
    run=tmp_path/rid
    w.atomic(run/'config.json',{})
    w.atomic(run/'docking/stage.json',{'status':'running'})
    w.atomic(run/'docking/progress.json',progress)
    monkeypatch.setattr(w,'live_record',lambda record,run_id:True)
    stage=next(row for row in w.status(rid)['stages'] if row['key']=='docking')
    assert stage['status']=='running'
    assert stage['counts']=={'input':8,'processed':3,'remaining':2,'failed':1}
    assert stage['substage']==expected_phase
