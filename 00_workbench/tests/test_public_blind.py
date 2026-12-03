"""Contracts for precommitted public data, native membrane setup, and reveal gates."""
import json
import os
from pathlib import Path
import shutil
import socket
import sys

import pytest

UI=Path(__file__).resolve().parents[1];ROOT=UI.parent
sys.path[:0]=[str(UI),str(ROOT/'02_docking/src'),str(ROOT/'03_virtual_screening/src')]
from scientific import artifacts as a
from webui import blind_jobs as jobs


def test_symlink_launcher_and_canonical_checkout_freeze_identical_sources(tmp_path, monkeypatch):
    from yuanhe import version

    monkeypatch.setattr(version, 'identity', lambda: {'source': {'verified': True, 'commit': 'test'}})
    expected = jobs.source()
    alias = tmp_path / 'linked-checkout'
    alias.symlink_to(jobs.ROOT, target_is_directory=True)
    monkeypatch.setattr(jobs, '__file__', str(alias / '00_workbench/webui/blind_jobs.py'))
    assert jobs.source() == expected

@pytest.fixture
def public(tmp_path, monkeypatch):
    root=tmp_path/'catalog';store=tmp_path/'jobs';monkeypatch.setenv('YUANHE_BLIND_CATALOG',str(root));monkeypatch.setenv('YUANHE_BLIND_JOBS',str(store))
    monkeypatch.setattr(jobs,'source',lambda:{'commit':'public-qa','worker_sha256':'a','protocol_sha256':'b'})
    panels=[]
    for index,split in enumerate(('DEV','HOLDOUT1','HOLDOUT2')):
        files=root/'scoring'/split;files.mkdir(parents=True)
        for name in jobs.INPUTS:(files/name).write_text('blind_id,smiles\nA,CCO\n' if name=='ligands.csv' else 'public fixture')
        panels.append(dict(id='p'+str(index),title=split,group='public',target='public',pdb_id='TEST',split=split,count=1,input_dir='scoring/'+split,
            files={name:a.digest(files/name) for name in jobs.INPUTS},labels='sealed/'+split+'.csv',labels_sha256='a'*64))
    a.atomic(root/'catalog.json',{'packages':panels});return root,store

def test_freeze_does_not_read_sealed_outcomes_and_guards_confirmation(public):
    root,store=public
    dev=jobs.create('p0');hold=jobs.create('p1');assert dev['can_start'] and not hold['can_start']
    assert len(jobs.overview()['runs'])==2 and jobs.create('p0')['id']==dev['id']
    assert set(p.name for p in (store/dev['id']/'inputs').iterdir())==jobs.INPUTS
    assert not (root/'sealed').exists()
    with pytest.raises(ValueError,match='development'):jobs.start(hold['id'])
    with pytest.raises(ValueError,match='predictions'):jobs.evaluate(dev['id'])
    with pytest.raises(ValueError):jobs.download(dev['id'],'../sealed/DEV.csv')

def test_corrupt_inputs_are_rejected(public):
    root,_=public;(root/'scoring/DEV/reference.sdf').write_text('changed')
    with pytest.raises(ValueError,match='input changed'):jobs.create('p0')

def test_duplicate_input_row_is_rejected(public):
    root,_=public
    path=root/'scoring/DEV/ligands.csv'
    path.write_text('blind_id,smiles\nA,CCO\nA,CCO\n')
    manifest=a.read(root/'catalog.json');manifest['packages'][0]['files']['ligands.csv']=a.digest(path)
    a.atomic(root/'catalog.json',manifest)
    with pytest.raises(ValueError,match='identifiers'):jobs.create('p0')

def test_changed_scientific_source_cannot_start_or_reveal(public,monkeypatch):
    dev=jobs.create('p0')['id']
    monkeypatch.setattr(jobs,'source',lambda:{'commit':'different_evaluator'})
    with pytest.raises(ValueError,match='source changed'):jobs.start(dev)
    with pytest.raises(ValueError,match='source changed'):jobs.evaluate(dev)

def test_public_replay_is_new_and_uses_its_own_development(public):
    _,store=public
    original=[jobs.create(pkg) for pkg in ('p0','p1','p2')]
    with pytest.raises(ValueError,match='Publish'):jobs.create('p0','new')
    for run in original:
        folder=store/run['id']
        row=jobs.state(folder)
        a.atomic(folder/'evaluation.json',{'decision':{'use_revision_for_confirmation':False},'panels':[]})
        row.update(status='completed',scores_sha256='b'*64,receipt_sha256='a'*64,evaluation_sha256=a.digest(folder/'evaluation.json'))
        a.atomic(folder/'state.json',row)
    assert jobs.get(original[0]['id'])['can_create_replay']
    with pytest.raises(ValueError,match='Publish'):jobs.create('p1','new')
    with pytest.raises(ValueError,match='existing'):jobs.create('p1','REPLAY-'+'1'*16)
    dev=jobs.create('p0','new')
    assert dev['is_replay'] and dev['previously_disclosed'] and dev['id']!=original[0]['id']
    assert jobs.create('p0')['id']==original[0]['id'] and jobs.create('p0',dev['replay_id'])['id']==dev['id']
    hold=jobs.create('p1',dev['replay_id'])
    assert hold['is_replay'] and not hold['can_start'] and jobs.create('p1')['can_start'] is False
    with pytest.raises(ValueError,match='development'):jobs.start(hold['id'])
    assert jobs.create('p0','new')['replay_id']!=dev['replay_id']

def test_installed_public_orientation_and_profile(tmp_path):
    pytest.importorskip('rdkit');import yaml
    from scientific.blind_score import membrane_profile
    from zvss.runctx import load_context
    inputs=UI/'public_blind/scoring/DEV';target=a.read(inputs/'target.json');pdb=inputs/'prepared_receptor.pdb'
    profile=membrane_profile(ROOT,tmp_path,pdb,target,inputs)
    proof=a.read(tmp_path/'orientation/verified_transfer.json')
    assert proof['coordinate_frame']=='exact_docking_receptor' and .99<proof['coverage']<1 and proof['rigid_fit_rmsd_A']<.02
    profile['structures']={'primary':{'pdb_id':target['pdb_id'],'chain':target['chain'],'role':'frozen reference'}}
    file=tmp_path/'target.yaml';file.write_text(yaml.safe_dump(profile));conf=ROOT/'03_virtual_screening/configs'
    import shutil
    shutil.copytree(conf,tmp_path/'configs');ctx=load_context(root=str(tmp_path),run_id='blind_test',target_profile=str(file),budget_config=str(conf/'budgets/quick.yaml'))
    assert ctx.config.target.screening_mode=='membrane_aware'

def test_configured_offline_target_verifies_native_sequence_and_mapping(tmp_path,monkeypatch):
    pytest.importorskip('rdkit');pytest.importorskip('gemmi')
    from scientific.blind_score import prepare_screening
    def forbid_network(*args):
        pytest.fail('Target preflight attempted a network connection')
    monkeypatch.setattr(socket.socket,'connect',forbid_network)
    inputs=UI/'public_blind/scoring/DEV'
    ctx,_=prepare_screening(ROOT,tmp_path,inputs/'prepared_receptor.pdb',a.read(inputs/'target.json'),'vina','stock')
    proof=a.read(tmp_path/'target_preflight.json')
    assert ctx.config.target.native_length==len(ctx.config.target.native_sequence)==412
    assert proof['mapped_observed_residues']==296 and proof['coordinate_matched_heavy_atoms']==2308
    assert proof['mapping_source']=='sifts_pdbx_sifts_xref_db' and not proof['allow_reference_network']

@pytest.mark.skipif(not os.getenv('YUANHE_BLIND_PROBE_VINA'),reason='Set the official Vina 1.2.7 path for an engineering probe')
def test_offline_probe_real_vina_and_native_selection(tmp_path,monkeypatch):
    from rdkit import Chem
    from sbvs2.docking.box import Box
    from scientific.blind_score import dock, prepare_screening, screening
    from zvss.stages import STAGE_ORDER
    def forbid_network(*args):
        pytest.fail('Native offline run attempted a network connection')
    monkeypatch.setattr(socket.socket,'connect',forbid_network)
    inputs=UI/'public_blind/scoring/DEV';target=a.read(inputs/'target.json');exe=os.environ['YUANHE_BLIND_PROBE_VINA']
    reference,=Chem.SDMolSupplier(str(inputs/'reference.sdf'))
    smiles=Chem.MolToSmiles(reference)
    shared=tmp_path/'probe';(shared/'poses').mkdir(parents=True)
    # Fixed non-panel engineering inputs. None of the benchmark ligand/label tables are opened.
    for bid,probe in [('ETHANOL','CCO'),('ACETAMIDE','CC(=O)N')]:
        result=dock(({'blind_id':bid,'smiles':probe},smiles,exe,inputs/'prepared_receptor.pdbqt',Box(tuple(target['center']),tuple(target['size']),'crystal'),shared))
        assert result['status']=='docked',result.get('error')
    for strategy in ['stock','crystal_consensus_v1']:
        folder=tmp_path/strategy;folder.mkdir();shutil.copytree(shared/'poses',folder/'poses')
        ctx,hints=prepare_screening(ROOT,folder,inputs/'prepared_receptor.pdb',target,exe,strategy)
        ranking,selection,mapping=screening(ctx,hints,folder)
        state=a.read(Path(ctx.run_dir)/'run_state.json')
        assert not state['errors'] and set(state['stages'])==set(STAGE_ORDER)
        assert set(mapping)=={'ETHANOL','ACETAMIDE'} and len(ranking)==2 and 'qualification' in selection
        if strategy=='crystal_consensus_v1':assert all(isinstance(row['activity_priority_score'],(int,float)) for row in ranking)
