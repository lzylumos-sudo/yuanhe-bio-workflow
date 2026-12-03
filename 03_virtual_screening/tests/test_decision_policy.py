"""Decision invariants: invalid poses and missing evidence must not win."""
import math
from types import SimpleNamespace
import pytest
from zvss.scoring.aggregate import representative_pose
from zvss.select.pipeline import _pareto, _exclusion


def entry(cid, affinity=-8., mechanism=2., strain=5., tier='A', score=.5):
    return dict(compound_id=cid, pose_id='p'+cid, state_id='s'+cid, tier=tier,
                tier_reasons=[], evidence_score=score,
                raw=dict(affinity=affinity, mechanism=mechanism, strain=strain),
                components=dict(affinity=.5, mechanism=.5), components_missing=[],
                flags=dict(excessive_strain=False))


def test_valid_pose_not_hidden_by_failed_high_score():
    poses=[dict(pose_id='bad',assess_status='fail',scores={'minimizedAffinity':-20}),
           dict(pose_id='good',assess_status='pass',scores={'minimizedAffinity':-7})]
    assert representative_pose(poses)['pose_id']=='good'


@pytest.mark.parametrize('missing',[None,float('nan'),float('inf')])
def test_unknown_strain_is_not_pareto_advantage(missing):
    rows=[entry('known'),entry('unknown',strain=missing)]
    assert [r['compound_id'] for r in _pareto(rows)]==['known']


def test_pareto_uses_raw_objectives_not_pool_percentiles():
    rows=[entry('good',affinity=-9.,mechanism=3.),entry('dominated',affinity=-7.,mechanism=1.)]
    assert [r['compound_id'] for r in _pareto(rows)]==['good']


def test_invalid_tier_cannot_appear_on_pareto_front():
    assert not _pareto([entry('failed',tier='D',strain=0)])


def test_hard_strain_failure_cannot_be_rescued_by_tier_a():
    row=entry('failed');row['flags']['excessive_strain']=True
    assert _exclusion(row,{},None) is not None


def test_crystal_priority_binds_reference_and_applies_to_native_selection(tmp_path):
    import hashlib
    from rdkit import Chem
    from zvss.scoring.activity_priority import apply
    from zvss.select.pipeline import _select

    reference = tmp_path / "reference.sdf"
    Chem.MolToMolFile(Chem.MolFromSmiles("CCO"), str(reference))
    settings = {"scoring.activity_priority": "crystal_consensus_v1",
                "scoring.crystal_reference_sdf": str(reference),
                "scoring.crystal_reference_sha256": hashlib.sha256(reference.read_bytes()).hexdigest()}
    ctx = SimpleNamespace(config=settings)
    entries = [entry("a", -9, score=1), entry("b", -9, score=0),
               entry("unknown", None), entry("bad_geometry", -30, tier="D")]
    poses = {}
    for row, smiles in zip(entries, ("c1ccccc1", "CCO", "CC", "CCO")):
        row["engine"] = "vina"
        poses[row["compound_id"]] = [{"pose_id": row["pose_id"], "canonical_smiles": smiles}]
    result = apply(ctx, entries, poses)
    assert result["eligible"] == 2
    assert [e["compound_id"] for e in entries[:2]] == ["b", "a"]
    assert all(e["activity_priority_score"] is None and _exclusion(e, {}, ctx) for e in entries[2:])
    assert _select(entries[:2], 1, diversity=0)[0]["compound_id"] == "b"
    assert entries[0]["evidence_score"] == 0
    settings["scoring.crystal_reference_sha256"] = "bad"
    with pytest.raises(ValueError, match="SHA-256"):
        apply(ctx, entries, poses)
