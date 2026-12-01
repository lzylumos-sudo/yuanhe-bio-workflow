from pathlib import Path
import sys

import pytest

from research import md_queue
from scientific import artifacts,membrane


@pytest.fixture
def stopped(tmp_path,monkeypatch):
    folder=tmp_path/'system'
    folder.mkdir()
    def dump(_gmx,path,stamp):
        value=path.read_text()
        return int(value) if value.isdigit() else None
    monkeypatch.setattr(membrane,'checkpoint_step',dump)
    phases={name:{'status':'completed','files':{'example':'hash'}} for name in membrane.MEMBRANE_PHASES[:-1]}
    for ext,content in {'.mdp':'nsteps = 5000\n','.tpr':'reviewed input','.xtc':'trajectory','.edr':'energy',
                        '.cpt':'500','.gro':'early frame','.log':'Step Time\n500 1.0\nFinished mdrun\n'}.items():
        (folder/('production'+ext)).write_text(content)
    phases['production']={'status':'running','tpr_sha256':artifacts.digest(folder/'production.tpr')}
    artifacts.atomic(folder/'progress.json',{'phases':phases})
    return folder


def test_graceful_early_stop_is_resumable_and_not_cpu_finalized(stopped):
    status=membrane.phase_resume_status(stopped,'gmx')
    assert (status['action'],status['checkpoint'],status['step'],status['target_step'],status['step_source'])==(
        'resume','production.cpt',500,5000,'checkpoint')
    assert not md_queue.phase_records_complete(stopped,'gmx')
    (stopped/'production.log').write_text('Step Time\n5000 10.0\nFinished mdrun\n')
    assert not md_queue.phase_records_complete(stopped,'gmx')
    (stopped/'production.cpt').write_text('5000')
    assert md_queue.phase_records_complete(stopped,'gmx')


def test_previous_and_backed_up_checkpoints_preserve_damaged_input(stopped,tmp_path):
    primary=stopped/'production.cpt'
    primary.write_text('broken')
    previous=stopped/'production_prev.cpt'
    previous.write_text('400')
    task='a'*32
    (stopped/'.md-task-id').write_text(task)
    backup=tmp_path/'durable'/task/'production';backup.mkdir(parents=True)
    saved=backup/'production.cpt';saved.write_text('500')
    artifacts.atomic(stopped/'production.runtime.json',{'backup':str(backup)})
    manifest={'files':{'production.tpr':'wrong input','production.cpt':artifacts.digest(saved)}}
    artifacts.atomic(backup/'manifest.json',manifest)
    assert membrane.phase_resume_status(stopped,'gmx')['checkpoint']==previous.name
    manifest['files']['production.tpr']=artifacts.digest(stopped/'production.tpr')
    artifacts.atomic(backup/'manifest.json',manifest)
    status=membrane.phase_resume_status(stopped,'gmx')
    assert status['checkpoint_storage']=='backup' and status['step']==500
    broken_hash=artifacts.digest(primary)
    membrane.install_phase_checkpoint(stopped,'production',status)
    assert primary.read_text()=='500'
    assert (stopped/'.md-recovery'/('production.cpt.'+broken_hash)).read_text()=='broken'
    assert membrane.phase_resume_status(stopped,'gmx')['checkpoint_storage']=='system'


def test_lost_trajectory_and_previously_dispatched_empty_folder_block_restart(stopped):
    (stopped/'production.xtc').unlink()
    assert membrane.phase_resume_status(stopped,'gmx')['action']=='blocked'
    for ext in ('.log','.edr','.gro','.cpt'):
        (stopped/('production'+ext)).unlink()
    artifacts.atomic(stopped/'production.runtime.json',{'argv':['gmx','mdrun']})
    assert membrane.phase_resume_status(stopped,'gmx')['action']=='blocked'


def test_old_project_without_progress_starts_only_if_no_orphaned_outputs(tmp_path):
    assert membrane.phase_resume_status(tmp_path)['action']=='start'
    (tmp_path/'em.log').write_text('untracked integration')
    assert membrane.phase_resume_status(tmp_path)['action']=='blocked'


def test_probe_already_at_target_finishes_without_mdrun(tmp_path,monkeypatch):
    probe=tmp_path/'checkpoint_acceptance'
    probe.mkdir()
    for name,content in {'probe.tpr':'tpr','step5000.cpt':'5000','probe.cpt':'10000',
                         'probe.log':'Step Time\n10000 20.0\nFinished mdrun\n',
                         'probe.gro':'frame','probe.xtc':'trajectory','probe.edr':'energy'}.items():
        (probe/name).write_text(content)
    artifacts.atomic(probe/'first_checkpoint.json',dict(sha256=artifacts.digest(probe/'step5000.cpt'),
                                                         tpr_sha256=artifacts.digest(probe/'probe.tpr')))
    monkeypatch.setattr(membrane,'checkpoint_step',lambda gmx,path,stamp:int(path.read_text()))
    monkeypatch.setattr(membrane.recovery,'supervised',lambda *a,**kw:pytest.fail('completed probe reran'))
    params=dict(temperature_K=310,production_ns=1,equilibration_ns=.1)
    assert membrane.checkpoint_probe(tmp_path,{'gmx':'gmx','seed':17},{'parameters':params})['status']=='passed'


def test_standalone_explicit_timeout_overrides_archived_nested_research(tmp_path,monkeypatch):
    from scientific import md_cli,md_recovery
    monkeypatch.setattr(md_cli,'validate',lambda folder:{'execution':{'research':{'md_task_timeout_seconds':60}}})
    observed=[]
    monkeypatch.setattr(membrane,'run',lambda root,config,params,out:observed.append(md_recovery.timeout_seconds(config)))
    monkeypatch.setenv('YUANHE_COMPUTE_FD','')
    monkeypatch.setattr(sys,'argv',['md_cli','run','--bundle',str(tmp_path),'--system-id','MD_x','--review-system',
                                     '--md-timeout-seconds','604800'])
    md_cli.main()
    assert observed==[604800]


def test_legacy_stage_completes_without_gpu_allocation_when_only_analysis_remains(stopped,monkeypatch):
    import md_stage
    from research import resources
    project=stopped.parent/'legacy'
    folder=project/'md_systems'/'MD_x'
    folder.parent.mkdir(parents=True)
    stopped.rename(folder)
    phases=artifacts.read(folder/'progress.json')['phases']
    phases['production']={'status':'completed','files':{'production.cpt':'hash'}}
    artifacts.atomic(folder/'progress.json',{'phases':phases})
    out=project/'gromacs';out.mkdir()
    monkeypatch.setattr(resources,'md_gpu_session',lambda *a:pytest.fail('CPU-only legacy finalization acquired GPU'))
    monkeypatch.setattr(md_queue,'copy_runtime_package',lambda p:p)
    def child(argv,**kwargs):
        req=artifacts.read(argv[-1])
        assert req['finalize_only'] and kwargs['env']['CUDA_VISIBLE_DEVICES']==''
        artifacts.atomic(Path(req['response']),{'compound_id':'C1'})
    monkeypatch.setattr(md_stage.subprocess,'run',child)
    assert md_stage.run_legacy(project,{'md_system_ids':['MD_x'],'gromacs_system_reviewed':True},out)==0
