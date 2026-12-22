from pathlib import Path
import json
import shutil

import pytest

from scientific import a2a_case as case

ROOT = Path(__file__).resolve().parents[2]


def config():
    return dict(structure=case.INPUT, receptor_chain="A", receptor_range=[2,307], pocket_radius=6)


def test_crystal_ligand_crop(tmp_path):
    counts = case.prepare(ROOT,config(),ROOT/case.INPUT,tmp_path)
    assert counts == dict(complexes=1,receptor_atoms=2292,pocket_atoms=187)
    assert not (tmp_path/"peptide_reference.pdb").exists()
    report = json.loads((tmp_path/"preparation.json").read_text())
    assert report["reference"] == "ZMA"
    pocket = (tmp_path/"receptor_prepared.pdb").read_text().splitlines()
    all_atoms = (ROOT/case.INPUT).read_text().splitlines()
    assert [r for r in pocket if r.startswith("ATOM")] == [
        r for r in all_atoms if r.startswith("ATOM") and r[21:27] in report["pocket_residues"]]


def test_a2a_rejects_wrong_chain_or_changed_receptor(tmp_path):
    cfg = config()
    with pytest.raises(ValueError, match="chain A"):
        case.verify(ROOT,dict(cfg,receptor_chain="B"),ROOT/case.INPUT)
    wrong = tmp_path/"changed.pdb"
    wrong.write_bytes((ROOT/case.INPUT).read_bytes()+b"\n")
    with pytest.raises(ValueError,match="checksum"):
        case.prepare(ROOT,cfg,wrong,tmp_path)


def test_a2a_rejects_wrong_screening_frame(tmp_path):
    with pytest.raises(ValueError,match="frozen prepared"):
        case.bind(ROOT,config(),ROOT/case.INPUT,tmp_path,{},ROOT/case.INPUT)


def test_frozen_docking_inputs():
    folder = (ROOT / case.INPUT).parent
    prepared = folder / "prepared_receptor.pdb"
    target = json.loads((folder / "target.json").read_bytes())
    cfg = dict(config(), docking_box={k: target[k] for k in ("center", "size")})
    case.check_docking(ROOT, cfg, prepared)
    with pytest.raises(ValueError, match="prepared receptor"):
        case.check_docking(ROOT, cfg, ROOT / case.INPUT)
    cfg["docking_box"]["center"][0] += 0.001
    with pytest.raises(ValueError, match="frozen docking box"):
        case.check_docking(ROOT, cfg, prepared)
