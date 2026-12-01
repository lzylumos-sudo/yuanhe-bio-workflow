import json
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace
import pytest
from research import md_queue
from scientific import membrane
from webui import workflow as w

def test_runtime_package_isolated_imports(tmp_path):
    package=tmp_path/'package';md_queue.copy_runtime_package(package)
    code='import sys;sys.path.insert(0,sys.argv[1]);from yuanhe.configuration import integration_steps;assert integration_steps(.01,2)==5000;from scientific import membrane;print("isolated-imports-ok")'
    result=subprocess.run([sys.executable,'-I','-c',code,str(package)],text=True,capture_output=True,check=True)
    assert 'isolated-imports-ok' in result.stdout
    assert (package/'VERSION').is_file() and (package/'configs/protocol_registry.yaml').is_file()
    assert 'yuanhe/configuration.py' in w.read(package/'SOURCE_FILES.json')

def test_cpu_routing_requires_all_phase_records(tmp_path):
    assert not md_queue.phase_records_complete(tmp_path)
    phases={name:{'status':'completed','files':{'x':'hash'}} for name in md_queue.PHASES}
    w.atomic(tmp_path/'progress.json',{'phases':phases})
    assert md_queue.phase_records_complete(tmp_path)
    phases['production']['status']='running';w.atomic(tmp_path/'progress.json',{'phases':phases})
    assert not md_queue.phase_records_complete(tmp_path)

def test_md_whitelist_is_exact():
    assert w._md_revision_allowed('00_workbench/research/md_queue.py')
    assert not w._md_revision_allowed('00_workbench/research/generation.py')
    assert not w._md_revision_allowed('00_workbench/research/assets.py')

@pytest.fixture
def completed(tmp_path,monkeypatch):
    folder=tmp_path/'run/md_systems/MD_a';folder.mkdir(parents=True)
    out=tmp_path/'run/gromacs/standalone_md';out.mkdir(parents=True)
    params={'temperature_K':310,'production_ns':.01,'equilibration_ns':.1,'replica_seed':17,'output_interval_ps':1}
    phases={};expected={}
    for phase in md_queue.PHASES:
        recipe=membrane.mdp(phase,params,17)
        steps=int(next(line.split('=')[1] for line in recipe.splitlines() if line.startswith('nsteps')))
        expected[phase]=steps
        values={'.tpr':'input','.mdp':recipe,'.log':'converged to Fmax < 1000\n' if phase=='em' else f'Step Time\n{steps} {steps*.002}\nFinished mdrun\n','.gro':'coordinates','.edr':'energy'}
        if phase!='em':values.update({'.cpt':'binary fixture','.xtc':'trajectory'})
        files={}
        for ext,value in values.items():
            p=folder/(phase+ext);p.write_text(value);files[p.name]=w.digest(p)
        phases[phase]={'status':'completed','files':files,'tpr_sha256':files[phase+'.tpr']}
    probe=folder/'checkpoint_acceptance';probe.mkdir();(probe/'probe.cpt').write_text('probe')
    w.atomic(probe/'acceptance.json',{'status':'passed','files':{'probe.cpt':w.digest(probe/'probe.cpt')}})
    commands=[]
    def dump(command,**kwargs):
        commands.append(command)
        assert command[1:3]==['dump','-cp']
        return SimpleNamespace(returncode=0,stdout='step = '+str(expected[Path(command[-1]).stem])+'\n',stderr='')
    monkeypatch.setattr(membrane.subprocess,'run',dump)
    return folder,{'parameters':params},{'phases':phases},out,commands

def test_cpu_finalization_checks_checkpoints_without_dynamics(completed):
    folder,meta,progress,out,commands=completed
    evidence=membrane.verify_completed_cpu(folder,meta,progress,'gmx',out)
    result=w.read(folder.parent.parent/evidence['path'])
    assert result['passed'] and result['mdrun_invoked'] is False
    assert len(commands)==4 and all(c[1]=='dump' for c in commands)

@pytest.mark.parametrize('failure',['missing_phase','tamper','missing_file_list','wrong_steps','changed_recipe'])
def test_finalization_rejects_incomplete_or_changed_data(completed,monkeypatch,failure):
    folder,meta,progress,out,commands=completed
    if failure=='missing_phase':progress['phases']['production']['status']='running'
    elif failure=='tamper':(folder/'production.cpt').write_text('changed')
    elif failure=='missing_file_list':del progress['phases']['production']['files']['production.cpt']
    elif failure=='changed_recipe':
        p=folder/'production.mdp';p.write_text(p.read_text().replace('nsteps = 5000','nsteps = 1'))
        progress['phases']['production']['files']['production.mdp']=w.digest(p)
    else:monkeypatch.setattr(membrane.subprocess,'run',lambda *a,**k:SimpleNamespace(returncode=0,stdout='step = 1\n',stderr=''))
    with pytest.raises((ValueError,RuntimeError)):membrane.verify_completed_cpu(folder,meta,progress,'gmx',out)

def test_cpu_ready_queue_does_not_take_gpu_lease(tmp_path,monkeypatch):
    d=tmp_path/'run';out=d/'gromacs';out.mkdir(parents=True)
    folder=d/'md_systems/MD_a';folder.mkdir(parents=True)
    w.atomic(folder/'system.json',{'status':'built','compound_id':'C1','parameters':{'production_ns':.01}})
    w.atomic(folder/'progress.json',{'phases':{name:{'status':'completed','files':{'x':'hash'}} for name in md_queue.PHASES}})
    cfg={'research':{'md_limit':1,'md_production_ns':.01,'md_concurrency':1,'md_gpu_min_free_mib':4096,'md_task_timeout_seconds':60},'md_system_ids':['MD_a'],'gromacs_system_reviewed':True}
    monkeypatch.setattr(md_queue,'disk_guard',lambda *a:None)
    monkeypatch.setattr(md_queue,'detect',lambda *a:{'gpus':[]})
    monkeypatch.setattr(md_queue,'gpu_lease',lambda *a:pytest.fail('CPU finalization must not acquire GPU'))
    monkeypatch.setattr(w,'lease_fds',lambda:())
    def child(command,**kwargs):
        request=w.read(command[-1]);assert request['finalize_only'] is True
        assert kwargs['env']['CUDA_VISIBLE_DEVICES']==''
        w.atomic(Path(request['response']),{'compound_id':'C1','production_end_ns':.01,'quality_observations':{'finite_trajectory':True,'constraint_warnings':False}})
    monkeypatch.setattr(md_queue.subprocess,'run',child)
    assert md_queue.run(d,cfg,out)==0
    assert w.read(out/'systems.json')[0]['cpu_finalization'] is True
