"""A research extension must use its own verified TPR/CPT and its own output."""
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scientific import artifacts as a, membrane, prepared_md, research_extension as ext
from webui import studio


@pytest.fixture
def project(tmp_path, monkeypatch):
    d=tmp_path/'YH-engineering'
    system=d/'md_systems/MD_original'
    system.mkdir(parents=True)
    a.atomic(system/'system.json', {'id':system.name,'status':'completed','compound_id':'public'})
    for name,contents in {'mdp':'nsteps = 500000\ndt = 0.002\n','log':'Step Time\n500000 1000.0\nFinished mdrun',
                          'tpr':'original TPR','cpt':'original checkpoint','xtc':'trajectory','gro':'coordinates'}.items():
        (system/('production.'+name)).write_text(contents)
    names={p.name:a.digest(p) for p in system.glob('production.*')}
    phases={name:{'status':'completed'} for name in membrane.MEMBRANE_PHASES}
    phases['production'].update(files=names,tpr_sha256=names['production.tpr'])
    a.atomic(system/'progress.json',{'phases':phases})
    monkeypatch.setattr(membrane,'checkpoint_step',lambda *args:500000)
    return d,system,{'gmx':'test-engine'}


def test_checkpoint_extension_freezes_original_only(project,monkeypatch):
    d,system,cfg=project
    frozen=ext.bind(d,cfg,system.name,.1)
    assert frozen==ext.bind(d,cfg,system.name,.1)
    assert frozen['parent']['final_step']==500000
    monkeypatch.setattr(prepared_md,'capture',lambda *args,**kwargs:'init-step = 0\nnsteps = 500000\ndt = 0.002\ntinit = 0')
    def engine(d,cfg,params,source,ns,folder,research_parent):
        assert source==system/'production.tpr' and ns==.1 and params['device']=='gpu'
        assert folder.is_relative_to(d/'md_extensions')
        assert (folder/'production.cpt').read_bytes()==(system/'production.cpt').read_bytes()
        assert research_parent['plan']=={'final_step':500000,'final_time_ps':1000}
        done={'plan':{'resume_step':500000,'resume_time_ps':1000,'final_step':550000,'final_time_ps':1100},'files':{}}
        a.atomic(folder/'continuation/completion.json',done)
        return done
    monkeypatch.setattr(prepared_md,'run',engine)
    attempt=d/'operations/attempt'
    a.atomic(attempt/'request.json',{'payload':frozen})
    a.atomic(attempt/'operation.json',{'kind':'md_extend','status':'completed'})
    a.atomic(attempt/'result.json',ext.run(d,cfg,frozen,attempt))
    monkeypatch.setattr(studio,'config',lambda rid:(d,cfg))
    row,=studio.extension_jobs(d.name,system.name)
    assert row['id']==frozen['extension_id'] and row['plan']['final_time_ps']==1100
    assert row['artifacts']==[f"md_extensions/{row['id']}/continuation/completion.json"]
    assert not (system/'continuation').exists()
    (d/row['artifacts'][0]).write_text('{}')
    assert studio.extension_jobs(d.name,system.name)[0]['status']=='blocked'


@pytest.mark.parametrize('damage',['tpr','cpt','log','step','duration'])
def test_extension_refuses_unverified_source_and_bad_duration(project,monkeypatch,damage):
    d,system,cfg=project
    if damage in ('tpr','cpt','log'):
        (system/('production.'+damage)).write_text('different')
    elif damage=='step':
        monkeypatch.setattr(membrane,'checkpoint_step',lambda *args:499999)
    with pytest.raises(ValueError):
        ext.bind(d,cfg,system.name,float('nan') if damage=='duration' else .1)
    assert not (d/'md_extensions').exists()


def test_part_checkpoint_and_bound_backup_choose_actual_step(tmp_path,monkeypatch):
    folder=tmp_path/'work';folder.mkdir()
    plan={'resume_step':500000,'final_step':550000}
    monkeypatch.setattr(membrane,'checkpoint_step',lambda gmx,path,stamp:int(path.read_text()))
    tpr=folder/'production.tpr';tpr.write_bytes(b'bound')
    (folder/'cont1.cpt').write_text('499999')
    part=folder/'cont1.part0002.cpt';part.write_text('515000')
    (folder/'cont1.part0003_prev.cpt').write_text('490000')
    (folder/'not-cont1.cpt').write_text('550000')
    assert prepared_md.continuation_checkpoint('gmx',folder,plan)==part
    assert prepared_md.continuation_checkpoint('gmx',folder,plan,final=True) is None
    (folder/'.md-task-id').write_text('a'*32)
    backup=tmp_path/('a'*32)/'cont1';backup.mkdir(parents=True)
    candidate=backup/'cont1.part0004.cpt';candidate.write_text('550000')
    a.atomic(folder/'cont1.runtime.json',{'backup':str(backup)})
    a.atomic(backup/'manifest.json',{'files':{'production.tpr':a.digest(tpr),candidate.name:a.digest(candidate)}})
    assert prepared_md.continuation_checkpoint('gmx',folder,plan,final=True)==candidate
    candidate.write_text('549999')
    assert prepared_md.continuation_checkpoint('gmx',folder,plan)==part
    (folder/'.md-task-id').write_text('b'*32)
    candidate.write_text('550000')
    assert prepared_md.continuation_checkpoint('gmx',folder,plan,final=True) is None
