"""Public 4EIY case. No peptide or assay label is used to build the pocket."""
import hashlib
import json
import math
import shutil
from pathlib import Path

INPUT = "00_workbench/public_blind/scoring/DEV/receptor.pdb"
LOCKS = {
    "receptor.pdb": "5e4b2fd814abb70a9de05edf5afb6999ce29f835af8f890f51672eb991177435",
    "reference.sdf": "abf9a6b95c5f407e1aca02977dd5fdc920652302acf63cb0237d1d3e6d14bf78",
    "prepared_receptor.pdb": "8e15065d5367ce019c8263cd85088be1c8d1bf699f14380ab52b2e37b46aa31c",
    "target.json": "18e7e1380e1ee54798332309abe7b89c4f917659fee4d0d47bf7d0340f9e72e6",
    "opm_reference.pdb": "3318c50a4115e7ef10b3fbfd00a450a2180e873a9d7fc5ff8c56418c45d9549f",
    "P29274.fasta": "fa327e00c2245b9aa5aa65816f078bdd5664de1531fb8404c2b5f60d8e96f239",
    "4eiy_updated.cif": "0bcc4974186b2bdbc16d5b79f18430803c5c28aca1f8f390d7ed5258a25a350b",
    "sequence_reference.json": "7c775c6bbe228666e61981e97cdf04799e8f91bac06ff9539eec5d519afaffc1",
}


def verify(root, config, receptor):
    if config["structure"] != INPUT or config["receptor_chain"] != "A" or config["receptor_range"] != [2, 307]:
        raise ValueError("A2A requires the packaged 4EIY chain A, range 2-307")
    folder = (root / INPUT).parent
    for name, expected in LOCKS.items():
        path = receptor if name == "receptor.pdb" else folder/name
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError("A2A input checksum mismatch for " + name)
    return folder


def prepare(root, config, receptor, out):
    from rdkit import Chem
    from scipy.spatial import cKDTree
    from .artifacts import atomic

    folder = verify(root, config, receptor)
    radius = float(config["pocket_radius"])
    if not math.isfinite(radius) or radius <= 0:
        raise ValueError("Invalid pocket radius")
    ligand, = Chem.SDMolSupplier(str(folder/"reference.sdf"))
    tree = cKDTree(ligand.GetConformer().GetPositions())
    atoms = [line for line in receptor.read_text().splitlines() if line.startswith("ATOM  ")]
    xyz = [[float(line[i:i+8]) for i in (30,38,46)] for line in atoms]
    near = {line[21:27] for line,dist in zip(atoms,tree.query(xyz)[0]) if dist <= radius}
    if not near:
        raise ValueError("No residues near the crystallographic ligand")
    pocket = [line for line in atoms if line[21:27] in near]
    shutil.copyfile(receptor, out/"receptor_full.pdb")
    shutil.copyfile(folder/"reference.sdf", out/"reference.sdf")
    (out/"receptor_prepared.pdb").write_text("\n".join(pocket)+"\nTER\nEND\n")
    target = json.loads((folder/"target.json").read_bytes())
    report = dict(structure_id="4EIY", reference="ZMA", pocket_radius_A=radius,
                  receptor=dict(range_atom_count=len(atoms), prepared_atom_count=len(pocket)),
                  pocket_residues=sorted(near), input_hashes=LOCKS,
                  reference_box=dict(center=target["center"], size=target["size"]))
    atomic(out/"preparation.json",report)
    return dict(complexes=1,receptor_atoms=len(atoms),pocket_atoms=len(pocket))


def bind(root, config, receptor, workspace, host, docked):
    import yaml
    from .blind_score import local_references, membrane_profile

    folder = verify(root, config, receptor)
    prepared = folder/"prepared_receptor.pdb"
    if hashlib.sha256(docked.read_bytes()).hexdigest() != LOCKS["prepared_receptor.pdb"]:
        raise ValueError("A2A screening requires the frozen prepared receptor")
    target = json.loads((folder/"target.json").read_bytes())
    seq,cif,_ = local_references(folder,target)
    ref = workspace/"references"
    ref.mkdir()
    shutil.copyfile(cif,ref/cif.name)
    shutil.copyfile(prepared,ref/"4EIY.pdb")
    profile = membrane_profile(root,workspace,prepared,target,folder)
    profile.update(native_sequence=seq,native_length=len(seq),structures_dir=str(ref),
                   structures={"primary":dict(pdb_id="4EIY",chain="A",role="4EIY receptor")})
    (workspace/"configs/targets/a2a_public.yaml").write_text(yaml.safe_dump(profile))
    host["paths"].update(structures_dir=str(ref),reference_structure=str(ref/"4EIY.pdb"))
    host["defaults"]["reference_structure_sha256"] = LOCKS["prepared_receptor.pdb"]


def check_docking(root, config, prepared):
    folder = verify(root, config, root / INPUT)
    if hashlib.sha256(prepared.read_bytes()).hexdigest() != LOCKS["prepared_receptor.pdb"]:
        raise ValueError("A2A requires the frozen prepared receptor")
    target = json.loads((folder / "target.json").read_bytes())
    box = config.get("docking_box") or {}
    if (box.get("units", "angstrom") not in ("angstrom", "A", "Å")
            or any(box.get(key) != target[key] for key in ("center", "size"))):
        raise ValueError("A2A requires the frozen docking box")
