import json
from pathlib import Path
import zipfile

import pytest

from research import lifecycle
from webui import workflow as w


def test_derived_selection_preserves_the_reviewed_receptor_but_requires_new_md_selection(tmp_path):
    from research.config import defaults
    parent=tmp_path/'parent';child=tmp_path/'child'
    receptor=parent/'operations'/'reviewed'/'receptor.pdb'
    receptor.parent.mkdir(parents=True);receptor.write_text('verified receptor')
    w.atomic(parent/'config.json',{})
    w.atomic(parent/'reviews/docking.json',{'docking_receptor':str(receptor.relative_to(parent)),
        'receptor_review':{'sha256':w.digest(receptor)}})
    w.atomic(parent/'reviews/gromacs.json',{'md_system_ids':['old-selection']})
    child.mkdir()
    proof=lifecycle._copy_selection(parent,child,[],{},defaults())
    assert (child/receptor.relative_to(parent)).read_bytes()==receptor.read_bytes()
    assert not (child/'reviews/gromacs.json').exists()
    assert proof['parent_run']=='parent' and not proof['generation_reused']


@pytest.mark.parametrize('source,predecessor',[('library','prepare'),('combined','reinvent4')])
def test_explicit_candidate_source_requires_predecessor_before_risk(tmp_path,monkeypatch,source,predecessor):
    cfg={'candidate_source':source,'imported_candidates':'ligands.csv','research':{'wetlab_min':1}}
    w.atomic(tmp_path/'config.json',cfg)
    w.atomic(tmp_path/'run.json',{'config_sha256':w.digest(tmp_path/'config.json')})
    class Lease:
        def close(self):pass
    monkeypatch.setattr(w,'run_dir',lambda rid:tmp_path)
    monkeypatch.setattr(w,'acquire_compute',lambda *args,**kwargs:Lease())
    monkeypatch.setattr(w,'verify_source',lambda d:None)
    stages=[row[0] for row in w.stages_for(cfg)]
    upstream=w.completed_upstream_keys(tmp_path)
    assert stages[stages.index('risk')-1]==predecessor and 'prepare' in upstream
    assert ('peptide2mol' in stages)==('reinvent4' in stages)==(source=='combined')
    assert ('peptide2mol' in upstream)==('reinvent4' in upstream)==(source=='combined')
    with pytest.raises(RuntimeError,match=predecessor):
        w.start('test','risk')
    if source=='library':
        with pytest.raises(ValueError,match='outside'):
            w.start('test','reinvent4')


@pytest.fixture
def handoff_run(tmp_path,monkeypatch):
    d=tmp_path/'runs'/'test'
    monkeypatch.setattr(w,'ROOT',tmp_path)
    monkeypatch.setattr(w,'run_dir',lambda rid:d)
    cfg={'research':{'md_production_ns':1,'wetlab_min':1,'wetlab_max':2}}
    w.atomic(d/'config.json',cfg);w.atomic(d/'resolved_config.json',cfg)
    systems=[];q=[];options={}
    for cid,scope in [('CMP_A','exploratory'),('CMP_B','formal')]:
        path=d/'availability/evidence'/(cid+'.json')
        w.atomic(path,{'identity':{'compound_id':cid}})
        options[cid]={'run_artifact':str(path.relative_to(d)),'sha256':w.digest(path)}
        q.append(dict(compound_id=cid,stereochemistry='specified_or_not_applicable',smiles='CCO',
                      risk={'status':'risk_screen_passed'}))
        systems.append(dict(compound_id=cid,files={},md_completed=True,md_analysis_completed=True,
                            analysis={'qualification':scope,'production_end_ns':1}))
    w.atomic(d/'gromacs/systems.json',systems)
    qualification=d/'docking/qualification/qualification.jsonl'
    qualification.parent.mkdir(parents=True)
    qualification.write_text(''.join(json.dumps(row)+'\n' for row in q))
    for stage,paths in [('availability',[v['run_artifact'] for v in options.values()]),('gromacs',['gromacs/systems.json']),
                        ('docking',['docking/qualification/qualification.jsonl'])]:
        w.atomic(d/stage/'stage.json',{'status':'completed','config_sha256':w.digest(d/'config.json'),
                                      'artifacts':{name:w.digest(d/name) for name in paths}})
    return d,options


def reviewed(evidence):
    return {'approved':True,'reviewer':'Regression reviewer','date':'2026-12-01','uncertainties':'Single trajectory',
            'synthesis_reviewed':True,'structural_reviewed':True,'synthesis_evidence':evidence}


def test_handoff_exploratory_stays_pending_with_complete_review(handoff_run):
    d,options=handoff_run
    selectable={row['compound_id']:row['synthesis_evidence'] for row in lifecycle.handoff_options('test')}
    assert selectable==options
    result=lifecycle.handoff('test',{cid:reviewed(evidence) for cid,evidence in options.items()})
    manifest=(d/result['manifest']).read_bytes()
    record=json.loads(manifest)
    assert [r['compound_id'] for r in record['ready']]==['CMP_B']
    assert [r['compound_id'] for r in record['pending']]==['CMP_A']
    assert record['pending'][0]['checks']['formally_qualified'] is False
    with zipfile.ZipFile(d/result['artifact']) as package:
        assert package.read('handoff.json')==manifest


@pytest.mark.parametrize('tampering',['other_candidate','legacy_other_candidate','evidence_drift','qualification_drift'])
def test_handoff_rejects_cross_candidate_or_drifted_evidence(handoff_run,tampering):
    d,options=handoff_run
    evidence=dict(options['CMP_B'])
    if tampering=='legacy_other_candidate':
        evidence={'path':str((d/evidence['run_artifact']).relative_to(w.ROOT)),'sha256':evidence['sha256']}
    elif tampering=='evidence_drift':
        path=d/options['CMP_A']['run_artifact'];path.write_text(path.read_text()+' ')
        evidence=options['CMP_A']
    elif tampering=='qualification_drift':
        path=d/'docking/qualification/qualification.jsonl';path.write_text(path.read_text()+'\n')
        evidence=options['CMP_A']
    with pytest.raises((ValueError,RuntimeError)):
        lifecycle.handoff('test',{'CMP_A':reviewed(evidence)})
    assert not (d/'wetlab').exists()
