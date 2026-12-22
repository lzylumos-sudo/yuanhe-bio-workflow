"""Build a self-contained classroom replay from local, public evidence."""
import argparse
import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TEMPLATE = ROOT / "06_websites/01_public_demo/yuanhe-public/docs/classroom.template.html"


def read(f):
    return json.loads(f.read_bytes())


def trace(f):
    points = [[float(line[i:i+8]) for i in (30, 38, 46)]
              for line in f.read_text().splitlines()
              if line.startswith("ATOM  ") and line[12:16].strip() == "CA"]
    if not points:
        raise ValueError("Missing reference coordinates")
    return points


def payload(run, control, preview=False):
    study_dir = ROOT / "docs/validation/dev02"
    study = read(study_dir / "audited.json")
    for panel in study["input_locks"]["panels"]:
        for key in ("scores", "labels"):
            if hashlib.sha256((study_dir / panel[key]).read_bytes()).hexdigest() != panel[key + "_sha256"]:
                raise ValueError("Development input changed")
    with (study_dir / "audit.csv").open() as stream:
        roles = Counter(row["selection"] for row in csv.DictReader(stream))
    if roles != {"abstain": 83, "preliminary": 6, "exploratory": 3}:
        raise ValueError("Update the narrative for changed evidence")
    if study["bootstrap"]["valid"] != 1289 or round(study["macro"]["zvss"]["delta_ap_vs_vina"], 5) != .00976:
        raise ValueError("Study results differ from the registered classroom replay")
    reference = read(control / "acceptance.json")
    if reference["threshold_A"] != 2 or sorted(r["seed"] for r in reference["runs"]) != [17, 41, 97]:
        raise ValueError("Unexpected reference controls")
    for name, expected in reference["artifact_sha256"].items():
        path = (control / name).resolve()
        if not path.is_relative_to(control.resolve()) or hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError("Reference artifact changed")
    controls = [dict(seed=int(row["seed"]), top1_rmsd_A=float(row["top1_rmsd_A"])) for row in reference["runs"]]
    if any(not math.isfinite(r["top1_rmsd_A"]) or r["top1_rmsd_A"] < 0 for r in controls):
        raise ValueError("Invalid pose result")
    folder = run / "generate-seeds"
    gen = []
    for seed in [17, 29]:
        src = folder / f"seed_{seed}"
        if (src / "candidates.json").exists():
            report = read(src / "candidates.json")
            stats = report["report"]
            completed = int(stats["completed"])
            valid = sum(r["valid"] is True for r in report["candidates"])
            if completed != 20 or valid != stats["valid"] or read(src / "manifest.json")["status"] != "completed":
                raise ValueError("Incomplete generation")
        elif preview:
            completed = valid = 0
        else:
            raise ValueError("Wait for both generation runs")
        gen.append(dict(seed=seed, completed=completed, valid=valid))
    if not preview:
        proof = read(folder / "stage_success.json")
        if proof["status"] != "success" or len(proof["outputs"]) < 2:
            raise ValueError("Missing generation evidence")
        for record in proof["outputs"]:
            path = Path(record["path"]).resolve()
            if not path.is_relative_to(folder.resolve()) or hashlib.sha256(path.read_bytes()).hexdigest() != record["sha256"]:
                raise ValueError("Generation evidence changed")
    return dict(study={"panels": study["panels"], "macro": study["macro"]},
                traces=[trace(run / "prepare" / n) for n in ("receptor_full.pdb", "peptide_reference.pdb")],
                generation=gen, preview=preview, control=controls)


def linked_case(base):
    from classroom_analyze import analyze
    from rdkit import Chem
    from rdkit.Chem import Draw
    import base64
    import io
    docking = base / "docking"
    records = read(docking/"results.json")
    selected = records["selected"]
    row = records["records"][selected]
    src = base / "generation/candidates.json"
    if hashlib.sha256(src.read_bytes()).hexdigest() != read(docking/"inputs.json")["source"]:
        raise ValueError("Generator output changed")
    if row["smiles"] not in [i["canonical_smiles"] for i in read(src)["candidates"]]:
        raise ValueError("Missing generation lineage")
    file = docking/"poses"/(selected+".sdf")
    if hashlib.sha256(file.read_bytes()).hexdigest() != row["pose_sdf_sha256"]:
        raise ValueError("Changed pose")
    m = Chem.MolFromSmiles(row["smiles"])
    first = next(iter(Chem.SDMolSupplier(str(file))))
    built = Chem.MolFromMolFile(str(base/"amber01/selected.mol"))
    if len({Chem.MolToInchiKey(v) for v in (m, first, built)}) != 1:
        raise ValueError("Inconsistent identity")
    buf = io.BytesIO()
    Draw.MolToImage(m, size=(720,360)).save(buf,format="PNG")
    import numpy as np
    coords = {}
    md = analyze(base/"md01",coords)
    with np.load(base/"md01/reference.npz") as ref:
        initial = ref["xyz"][ref["ligand"]]
    if np.max(np.linalg.norm(initial - built.GetConformer().GetPositions() -
                             (initial - built.GetConformer().GetPositions()).mean(0), axis=1)) > .01:
        raise ValueError("Topology and selected ligand atom order mismatch")
    bonds = [[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] for b in built.GetBonds()]
    geometry = dict(coords=coords,initial=initial.tolist(),bonds=bonds,
                    elements=[a.GetSymbol() for a in built.GetAtoms()])
    return dict(name=selected,geometry=geometry,score=row["vina_best"],contacts=row["contacts"],
                report=read(src)["report"],docked=sum(bool(x.get("pose_count")) for x in records["records"].values()),
                passed=sum(not x["reject"] for x in records["records"].values()),
                image=base64.b64encode(buf.getvalue()).decode("ascii"),md=md)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("run", "control", "output", "case"):
        parser.add_argument("--"+k, type=Path, required=True)
    parser.add_argument("--preview", action="store_true")
    opts = parser.parse_args()
    data = payload(opts.run, opts.control, opts.preview)
    data["linked"] = linked_case(opts.case)
    raw = json.dumps(data, ensure_ascii=True, allow_nan=False).replace("<", r"\u003c")
    with opts.output.open("x", encoding="utf-8") as dst:
        dst.write(TEMPLATE.read_text(encoding="utf-8").replace("__PAYLOAD__", raw))


if __name__ == "__main__":
    main()
