"""Frozen-pool evaluation must preserve missing scores, cutoff ties and paired draws."""
import csv
import hashlib

import numpy as np
import pytest

from zvss.blind_validation import Ranking, _decision, evaluate


def test_increment_requires_positive_estimate_and_lower_bound():
    metric = {"ef10": 1.5, "ef10_ci95": [1.03, 2.1], "delta_ap_vs_vina": -0.001,
              "delta_ap_vs_vina_ci95": [0.001,0.08]}
    result = _decision(metric, {"ef10": 1.5}, True, "development", "zvss")
    assert result["enrichment_supported"] and result["use_revision_for_confirmation"]
    assert not result["increment_over_vina_supported"]


def test_weighted_ties_match_the_expanded_sample():
    ids = ["d", "c", "b", "a"]
    scores = [(1,), None, (2,), (1,)]
    labels = np.array([1, 1, 1, 0])
    weights = np.array([2, 1, 2, 3])
    result = Ranking(ids, scores).metrics(labels, weights)
    expanded_ids = [f"{i}-{j}" for i, w in zip(ids, weights) for j in range(w)]
    expanded = [s for s, w in zip(scores, weights) for _ in range(w)]
    expected = Ranking(expanded_ids, expanded).metrics(np.repeat(labels, weights), np.ones(8,dtype=int))
    assert result == expected
    assert result["roc_auc"] == pytest.approx(0.6)
    assert result["ap"] == pytest.approx((2 + 2*4/7 + 5/8)/5)
    absent = Ranking(["a", "b"], [None, None]).metrics(np.array([1,0]), np.ones(2,dtype=int))
    assert absent["hits"] == 0 and absent["unscored_in_top"] == 1
    assert absent["ap"] == absent["roc_auc"] == 0.5


def test_locked_pool_and_native_abstention(tmp_path):
    ids = [f"mol{i}" for i in range(12)]
    def write(name, fields, rows):
        dest = tmp_path/name
        with dest.open("w", newline="") as f:
            writer=csv.writer(f)
            writer.writerow(fields)
            writer.writerows(rows)
        return hashlib.sha256(dest.read_bytes()).hexdigest()
    score_hash = write("scores.csv", ["blind_id","vina_best","heavy_atoms","zvss_tier","zvss_evidence","selection_role"],
                       [(key, -j-1, 10, "B", j, "") for j,key in enumerate(ids)])
    label_hash = write("labels.csv", ["blind_id","active","scaffold"], [(k,j%2,k) for j,k in enumerate(ids)])
    spec = dict(name="test",scores="scores.csv",scores_sha256=score_hash,labels="labels.csv",labels_sha256=label_hash)
    result = evaluate(tmp_path,{"panels":[spec]},samples=120)
    assert result["panels"][0]["native_shortlists"]["primary"]["selected"] == 0
    assert result["macro"]["zvss"]["delta_ap_vs_vina_ci95"] == [0.0,0.0]
    with pytest.raises(ValueError,match="SHA-256"):
        evaluate(tmp_path,{"panels":[dict(spec,scores_sha256="bad")]},samples=100)


def test_crystal_control_preserves_frame_and_equivalent_atoms(tmp_path):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from zvss.crystal_control import assess

    ref = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    assert AllChem.EmbedMolecule(ref, randomSeed=17) == 0
    ref_path, poses = tmp_path/"ref.sdf", tmp_path/"poses.sdf"
    Chem.MolToMolFile(ref,str(ref_path))
    reversed_order = Chem.RenumberAtoms(ref, list(reversed(range(ref.GetNumAtoms()))))
    shifted = Chem.Mol(ref)
    conformer = shifted.GetConformer()
    for i in range(shifted.GetNumAtoms()):
        pt = conformer.GetAtomPosition(i)
        conformer.SetAtomPosition(i, (pt.x + 3.0, pt.y, pt.z))
    with Chem.SDWriter(str(poses)) as writer:
        writer.write(shifted)
        writer.write(reversed_order)
    result = assess(ref_path, poses)
    assert result["top1_rmsd_A"] == pytest.approx(3, abs=1e-4)
    assert result["best_rmsd_A"] == pytest.approx(0, abs=1e-4) and result["best_mode"] == 2


def test_parent_collapse_and_paired_intervals(tmp_path):
    ids = [f"b{i:02d}" for i in range(21)]
    pred = tmp_path/"pred.csv"
    truth = tmp_path/"truth.csv"
    with pred.open("w",newline="") as a, truth.open("w",newline="") as b:
        w, y = csv.writer(a), csv.writer(b)
        w.writerow(["blind_id","parent_inchikey","vina_best","heavy_atoms","zvss_tier","zvss_evidence","reference_similarity"])
        y.writerow(["blind_id","active","scaffold"])
        for i, bid in enumerate(ids):
            j = i % 20
            key = chr(65+j)*14 + "-ABCDEFGHIJ-A"
            w.writerow([bid,key,-j,10,"B",j if j!=19 else "",j/20])
            y.writerow([bid,j%2,str(j)])
    panel = dict(name="synthetic", scores=pred.name, labels=truth.name,
                 scores_sha256=hashlib.sha256(pred.read_bytes()).hexdigest(),
                 labels_sha256=hashlib.sha256(truth.read_bytes()).hexdigest())
    report = evaluate(tmp_path,{"panels":[panel]},samples=150)
    row = report["panels"][0]
    assert (row["n"],row["duplicates"]) == (20,1)
    assert row["methods"]["zvss"]["ranking"][-1] == "b19"
    assert row["methods"]["zvss"]["k"] == 2
    assert row["methods"]["vina"]["ef10"] == 1
    assert report["macro"]["vina"]["paired"]["reference_similarity"]["ap"]["ci95"] == [0,0]


def test_development_stop_is_distinct_from_confirmation_support():
    metric = {"ef10": 1.1, "delta_ap_vs_vina": 0.01}
    result = _decision(metric, {"ef10": 1.1}, False, "development", "zvss")
    assert result["development_target_met"] and not result["use_revision_for_confirmation"]
    assert not result["enrichment_supported"] and not result["increment_over_vina_supported"]
    for ef, gain, baseline in [(1, 0.1, 1), (1.1, 0, 1), (1.1, 0.1, 1.2)]:
        row = {"ef10": ef, "delta_ap_vs_vina": gain}
        assert not _decision(row, {"ef10": baseline}, False, "development", "zvss")["development_target_met"]
