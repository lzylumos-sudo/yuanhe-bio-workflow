"""Build the public teaching complex, preserving the selected coordinates."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

from rdkit import Chem
import numpy as np


def run(name, *args):
    with Path(name+".log").open("x") as log:
        subprocess.run([name, *args], stdout=log, stderr=subprocess.STDOUT, check=True)


def main(docking, receptor):
    rows = json.loads((docking/"results.json").read_bytes())
    selected = rows["selected"]
    if not selected or rows["records"][selected]["reject"]:
        raise ValueError("No passing pose")
    pose = docking/"poses"/(selected+".sdf")
    if hashlib.sha256(pose.read_bytes()).hexdigest() != rows["records"][selected]["pose_sdf_sha256"]:
        raise ValueError("Selected pose changed")
    m = next(iter(Chem.SDMolSupplier(str(pose))))
    if Chem.MolToInchiKey(m) != Chem.MolToInchiKey(Chem.MolFromSmiles(rows["records"][selected]["smiles"])):
        raise ValueError("Pose identity changed")
    m = Chem.AddHs(m, addCoords=True)
    Chem.MolToMolFile(m, "selected.mol")
    shutil.copyfile(receptor, "protein.pdb")
    run("antechamber", "-i","selected.mol","-fi","mdl","-o","lig.mol2","-fo","mol2",
        "-at","gaff2","-c","bcc","-nc","0","-rn","LIG","-s","2")
    run("parmchk2","-i","lig.mol2","-f","mol2","-o","lig.frcmod","-s","gaff2")
    if "ATTN" in Path("lig.frcmod").read_text():
        raise ValueError("Missing parameters require review")
    atoms = Path("lig.mol2").read_text().split("@<TRIPOS>ATOM")[1].split("@<TRIPOS>BOND")[0].strip().splitlines()
    xyz = np.array([[float(x) for x in line.split()[2:5]] for line in atoms])
    if np.linalg.norm(xyz-m.GetConformer().GetPositions(), axis=1).max() > .002:
        raise ValueError("Coordinate transfer failed")
    Path("system.in").write_text("""source leaprc.protein.ff14SB
source leaprc.gaff2
source leaprc.water.tip3p
loadamberparams lig.frcmod
LIG = loadmol2 lig.mol2
protein = loadpdb protein.pdb
complex = combine { protein LIG }
check complex
solvatebox complex TIP3PBOX 10.0
addions complex Na+ 0
addions complex Cl- 0
saveamberparm complex system.prmtop system.inpcrd
savepdb complex solvated.pdb
quit
""")
    run("tleap", "-f","system.in")
    if not Path("system.prmtop").is_file() or "Errors = 0" not in Path("tleap.log").read_text():
        raise ValueError("Inspect topology logs")


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
