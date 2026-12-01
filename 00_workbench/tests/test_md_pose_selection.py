import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from research import md_queue
from scientific import artifacts, membrane
from scientific.ligand_identity import CandidateRejected, checked_pose, registered_molecule, select_screening_row
# The workbench loads the registered docking-module path for its scientific adapter.
from webui import workflow
from yuanhe_preflight.common import identity


def test_selected_pose_uses_upstream_compound_and_state():
    registry = [{**identity(smi), 'id': name} for name, smi in [('ethanol', 'CCO'), ('ether', 'COC')]]
    first, second = [{**registry[0], 'smiles': 'COC', 'pose_id': 'P1', 'sdf': f'{i}/pose.sdf'} for i in ('r1', 'r2')]
    with pytest.raises(ValueError, match='traceable'):
        select_screening_row([first, second], {'compound_id': first['compound_id'], 'pose_id': 'P1'})
    selected = select_screening_row([first, second], second)
    assert selected == second
    record = registered_molecule(selected, registry)
    assert record['id'] == 'ethanol'
    mol = Chem.AddHs(Chem.MolFromSmiles('COC'))
    assert AllChem.EmbedMolecule(mol, randomSeed=7) == 0
    with pytest.raises(CandidateRejected, match='connectivity_or_bond_order'):
        checked_pose(record['smiles'], (Chem.MolToMolBlock(mol)+'\n$$$$\n').encode())
    with pytest.raises(CandidateRejected, match='registered'):
        registered_molecule(selected, registry[1:])


def test_batch_uses_fallback_after_skip_without_exceeding_budget(tmp_path, monkeypatch):
    out = tmp_path / 'operations/active'
    out.mkdir(parents=True)
    rejected = {'compound_id': 'bad', 'pose_id': 'P1', 'sdf': 'r1/bad.sdf'}
    artifacts.atomic(tmp_path / 'operations/old/skipped_pose.json', {**rejected, 'reason': 'force_plateau'})
    invoked = []
    def build_one(d, cfg, p, folder):
        invoked.append((p['compound_id'], p['pose_id'], p['sdf']))
        return {'system_id': 'MD_test'}
    monkeypatch.setattr(membrane, 'build_one', build_one)
    chosen = [rejected, {'compound_id': 'good', 'pose_id': 'P2', 'sdf': 'good.sdf'},
              {'compound_id': 'spare', 'pose_id': 'P3', 'sdf': 'spare.sdf'}]
    result = membrane.build(tmp_path, {'research': {'md_limit': 1}}, {'selected_poses': chosen}, out)
    assert invoked == [('good', 'P2', 'good.sdf')]
    assert [r['status'] for r in result['candidates']] == ['skipped', 'built', 'not_started']
    assert result['candidates'][0]['reason'] == 'force_plateau'
    assert not membrane.skip_reason({**rejected,'sdf':'r2/bad.sdf'}, membrane.previous_skips(tmp_path))


def test_queue_rejects_nonready_system_at_review_and_skips_legacy_members(tmp_path):
    attrs={'compound_id':'C','parameters':{'production_ns':1}}
    for ident,status in [('MD_bad','skipped'),('MD_good','built')]:
        artifacts.atomic(tmp_path/'md_systems'/ident/'system.json',{**attrs,'status':status,'error':'force_plateau'})
    cfg={'research':{'md_limit':1,'md_production_ns':1}}
    with pytest.raises(ValueError,match='not ready'):
        md_queue.validate_selection(tmp_path,cfg,['MD_bad'])
    skipped={}
    md_queue.validate_selection(tmp_path,cfg,['MD_bad','MD_good'],skipped=skipped)
    assert skipped=={'MD_bad':{'status':'skipped','reason':'force_plateau'}}
