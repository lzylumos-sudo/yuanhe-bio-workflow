import sys
from pathlib import Path
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from webui import workflow as w

@pytest.fixture
def stopped(tmp_path,monkeypatch):
 monkeypatch.setattr(w,'RUNS',tmp_path)
 monkeypatch.setattr(w,'ROOT',tmp_path)
 monkeypatch.setattr(w,'UI',tmp_path/'00_workbench')
 d=tmp_path/'case';d.mkdir()
 w.atomic(d/'config.json',{'fixed':True})
 for name in ('prepare','peptide2mol','reinvent4','docking','screening'):
  w.atomic(d/name/'stage.json',{'status':'completed','config_sha256':w.digest(d/'config.json'),'artifacts':{}})
 initial={'01_molecule_generation/src/a.py':'same','03_virtual_screening/src/zvss/a.py':'old'}
 w.atomic(d/'source_snapshot.json',initial)
 current={**initial,'03_virtual_screening/src/zvss/a.py':'new'}
 monkeypatch.setattr(w,'source_snapshot',lambda:current)
 monkeypatch.setattr(w,'start',lambda rid,stage:{'id':rid,'stage':stage})
 return d,current

def test_revision_preserves_original_and_checks_upstream(stopped):
 d,current=stopped;original=w.digest(d/'source_snapshot.json');upstream=w.digest(d/'docking/stage.json')
 assert w.rescreen('case')['stage']=='screening'
 assert w.digest(d/'source_snapshot.json')==original
 assert w.digest(d/'docking/stage.json')==upstream
 assert len(list((d/'attempts').glob('screening_revision_*/stage.json')))==1
 w.verify_source(d)
 current['01_molecule_generation/src/a.py']='changed'
 with pytest.raises(ValueError):w.verify_source(d)

def test_revision_refuses_changed_inference(stopped):
 d,current=stopped;current['01_molecule_generation/src/a.py']='changed'
 with pytest.raises(ValueError,match='Upstream'):w.rescreen('case')
 assert (d/'screening/stage.json').is_file()

def test_revision_refuses_existing_md(stopped):
 d,_=stopped;w.atomic(d/'md_systems/MD_one/system.json',{'status':'built'})
 with pytest.raises(ValueError,match='Downstream'):w.rescreen('case')

def test_revision_refuses_tampered_upstream(stopped):
 d,_=stopped
 w.atomic(d/'docking/stage.json',{'status':'completed','config_sha256':'bad','artifacts':{}})
 with pytest.raises(RuntimeError):w.rescreen('case')

def test_rescreen_route_binds_run_id(monkeypatch):
 import json
 from webui import server
 monkeypatch.setattr(w,'rescreen',lambda rid:{'id':rid})
 status,_,payload=server.dispatch('POST','/api/project/run/case/rescreen',{}, {})
 assert status==202 and json.loads(payload)['id']=='case'

def test_md_continuation_preserves_all_upstream(stopped):
 d,current=stopped
 current['00_workbench/scientific/membrane.py']='repaired'
 before={k:w.digest(d/k/'stage.json') for k in ('prepare','peptide2mol','reinvent4','docking','screening')}
 result=w.continue_md('case')
 assert result['status']=='verified'
 assert before=={k:w.digest(d/k/'stage.json') for k in before}
 w.verify_source(d)
 current['02_docking/src/engine.py']='changed'
 with pytest.raises(ValueError):w.continue_md('case')

def test_md_continuation_rejects_tampered_screening(stopped):
 d,_=stopped
 w.atomic(d/'screening/stage.json',{'status':'completed','config_sha256':'changed'})
 with pytest.raises(RuntimeError):w.continue_md('case')


def test_revision_before_first_screen_preserves_upstream(stopped):
 import shutil
 d,current=stopped
 shutil.rmtree(d/'screening')
 assert w.rescreen('case')['stage']=='screening'
 proof=w.read(next((d/'source_revisions').glob('*.json')))
 assert proof['previous_screening_stage_sha256'] is None
 w.verify_source(d)


def external_case(d):
 w.atomic(d/'config.json',{'imported_candidates':'public.csv','research':{'external_limit':1}})
 for name in ('prepare','risk','availability','docking','screening'):
  w.atomic(d/name/'stage.json',{'status':'completed','config_sha256':w.digest(d/'config.json'),'artifacts':{}})
 for name in ('peptide2mol','reinvent4'):(d/name/'stage.json').unlink()

def test_external_rescreen_verifies_actual_chain_without_inventing_generation(stopped):
 d,_=stopped;external_case(d)
 assert w.rescreen('case')['stage']=='screening'
 proof=w.read(next((d/'source_revisions').glob('*.json')))
 assert set(proof['upstream_stage_records'])=={'prepare','risk','availability','docking'}
 assert not (d/'peptide2mol/stage.json').exists()
 assert not (d/'reinvent4/stage.json').exists()

def test_external_md_continuation_verifies_actual_chain(stopped):
 d,_=stopped;external_case(d)
 result=w.continue_md('case')
 assert result['upstream_stages']==['prepare','risk','availability','docking','screening']

def test_mixed_or_partial_generation_cannot_be_silently_skipped(stopped):
 d,_=stopped;external_case(d)
 w.atomic(d/'reinvent4/candidates.json',[{'smiles':'CC'}])
 with pytest.raises(RuntimeError,match='reinvent4'):w.rescreen('case')
 assert (d/'screening/stage.json').exists()

def test_external_requires_risk_and_availability_evidence(stopped):
 d,_=stopped;external_case(d);(d/'availability/stage.json').unlink()
 with pytest.raises(RuntimeError,match='availability'):w.rescreen('case')
