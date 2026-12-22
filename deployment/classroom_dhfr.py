"""Public teaching case. Run with the workbench runtime Python."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski
from scipy.spatial import cKDTree

CORE = "Nc1nc(=O)c2nc(CNc3ccc(C(=O)N[*:1])cc3)cnc2[nH]1"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, data):
    with path.open("x") as stream:
        json.dump(data, stream, indent=2, allow_nan=False)


def generate(root, runtime, out):
    from src.adapters import reinvent4
    gen = root / "01_molecule_generation"
    cfg = json.loads((root / "deployment/model_dependencies.json").read_bytes())["reinvent4"]
    report = reinvent4.run(scaffold_smiles=CORE, checkpoint=gen / cfg["prior"],
                           checkpoint_sha256=cfg["prior_sha256"], output_dir=out / "generation",
                           budget=20, seed=41, device="cpu", executable=runtime / "envs/reinvent4/bin/reinvent",
                           repo=gen / "vendor/REINVENT4")
    print(report["report"])


def reason(mol, ref):
    if mol is None or len(Chem.GetMolFrags(mol)) != 1:
        return "invalid"
    if Chem.MolToInchiKey(mol) == Chem.MolToInchiKey(ref):
        return "reference"
    if Chem.GetFormalCharge(mol) or any(a.GetSymbol() not in {"H","C","N","O","F","S","Cl"} for a in mol.GetAtoms()):
        return "charge_or_element"
    if Descriptors.MolWt(mol)>500 or Lipinski.NumRotatableBonds(mol)>10 or Lipinski.NumHDonors(mol)>5 or Lipinski.NumHAcceptors(mol)>10:
        return "property_limits"
    return None


def docking(root, runtime, out, control):
    from scientific.blind_score import dock
    from sbvs2.docking.box import Box
    proof = json.loads((control / "acceptance.json").read_bytes())
    if sorted(r["seed"] for r in proof["runs"]) != [17,41,97] or not all(r["top1_rmsd_A"]<=2 for r in proof["runs"]):
        raise ValueError("Reference controls failed")
    rec = control / "standalone/jobs/17/receptor.pdbqt"
    if digest(rec) != proof["artifact_sha256"][str(rec.relative_to(control))]:
        raise ValueError("Reference receptor changed")
    data = root / "02_docking/data"
    config = json.loads((data / "prepared/demo_1drf/box.json").read_bytes())
    box = Box(tuple(config["center"]), tuple(config["size"]), "reference_ligand")
    ref = next(iter(Chem.SDMolSupplier(str(data / "reference/FOL_crystal.sdf"))))
    atoms = [l for l in rec.read_text().splitlines() if l.startswith(("ATOM  ", "HETATM")) and not l.split()[-1].startswith("H")]
    tree = cKDTree([[float(l[i:i+8]) for i in (30,38,46)] for l in atoms])
    source = out / "generation/candidates.json"
    records, jobs = {}, []
    folder = out / "docking"
    (folder / "poses").mkdir(parents=True)
    for i, row in enumerate(json.loads(source.read_bytes())["candidates"]):
        bid = f"CLASS{i+1:03}"
        smiles = row["canonical_smiles"]
        mol = Chem.MolFromSmiles(smiles)
        reject = reason(mol, ref)
        records[bid] = dict(smiles=smiles, reject=reject)
        if not reject:
            jobs.append((dict(blind_id=bid,smiles=smiles), Chem.MolToSmiles(ref), str(runtime/"bin/vina"), rec, box, folder))
    save(folder / "inputs.json", dict(source=digest(source), receptor=digest(rec), records=records))
    with ProcessPoolExecutor(max_workers=6) as pool:
        for result in pool.map(dock, jobs):
            bid = result["blind_id"]
            row = records[bid]
            row.update(result)
            if result["status"] != "docked" or not math.isfinite(float(result["vina_best"])):
                row["reject"] = "docking"
                continue
            file = folder / "poses" / (bid+".sdf")
            mol = next(iter(Chem.SDMolSupplier(str(file))))
            if mol is None or Chem.MolToInchiKey(mol)!=Chem.MolToInchiKey(Chem.MolFromSmiles(row["smiles"])):
                row["reject"] = "identity"
                continue
            xyz = mol.GetConformer().GetPositions()
            row["min_distance_A"] = float(tree.query(xyz)[0].min())
            row["contacts"] = len({atoms[j][21:27] for hits in tree.query_ball_point(xyz,4.5) for j in hits})
            if row["min_distance_A"] < 1.5 or row["contacts"] < 3:
                row["reject"] = "geometry"
    passes = sorted((row["vina_best"], k) for k,row in records.items() if not row["reject"])
    save(folder / "results.json", dict(records=records, selected=passes[0][1] if passes else None))
    print(len(records),len(jobs),len(passes),passes[:1])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    for name in ["root","runtime","out","control"]:
        ap.add_argument("--"+name,type=Path,required=True)
    ap.add_argument("stage", choices=["generate","dock"])
    args = ap.parse_args()
    sys.path[:0] = [str(args.root / sub) for sub in ("01_molecule_generation","00_workbench","02_docking/src")]
    if args.stage == "generate":
        generate(args.root,args.runtime,args.out)
    else:
        docking(args.root,args.runtime,args.out,args.control)
