"""Run from the development snapshot directory with Biopython and RDKit."""
import csv
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.MolStandardize.rdMolStandardize import FragmentParent
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles

ROOT = Path(__file__).resolve().parents[2]
hashes = {}


def checked(path):
    path = Path(path)
    hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    return path


def structure(code, accession, ligand):
    data = MMCIF2Dict(str(checked(code + ".cif")))
    fasta = checked(accession + ".fasta").read_text().splitlines()
    if accession != fasta[0].split("|")[1]:
        raise ValueError(accession)
    sequence = "".join(fasta[1:])

    def rows(prefix, names):
        return zip(*(data[prefix + "." + n] for n in names.split()), strict=True)

    mapping = {}
    for chain, acc, start, end, first, last in rows(
        "_struct_ref_seq", "pdbx_strand_id pdbx_db_accession seq_align_beg seq_align_end db_align_beg db_align_end"
    ):
        if acc != accession:
            continue
        for i, j in zip(range(int(start), int(end)+1), range(int(first), int(last)+1), strict=True):
            mapping[chain, str(i)] = j
    atoms, ligands = {}, {}
    for group, chain, i, res, x, y, z, element, occ in rows(
        "_atom_site", "group_PDB auth_asym_id label_seq_id label_comp_id Cartn_x Cartn_y Cartn_z type_symbol occupancy"
    ):
        if element == "H" or float(occ) <= 0:
            continue
        point = [float(x), float(y), float(z)]
        if res == ligand:
            ligands.setdefault(chain, []).append(point)
        elif group == "ATOM":
            atoms.setdefault((chain, i, res), []).append(point)
    if not ligands:
        raise ValueError(ligand)
    result = {}
    for chain, coords in ligands.items():
        mutations, contacts, unmapped, observed = [], [], [], []
        for (c, i, res), points in atoms.items():
            if c != chain:
                continue
            distance = np.linalg.norm(np.array(points)[:, None] - coords, axis=-1).min()
            j = mapping.get((c, i))
            if j is None:
                if distance <= 5:
                    unmapped.append(i)
                continue
            observed.append(j)
            if sequence[j-1] != seq1(res):
                mutations.append([sequence[j-1] + str(j) + seq1(res), round(float(distance), 3)])
            if distance <= 5:
                contacts.append(j)
        result[chain] = dict(observed=len(set(observed)), mutations=mutations,
                             contacts=sorted(contacts), unmapped_contacts=unmapped, ligand_atoms=len(coords))
    return result


def features(smiles):
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    out = {}
    for s in smiles:
        mol = FragmentParent(Chem.MolFromSmiles(s))
        Chem.SanitizeMol(mol)
        out[Chem.MolToInchiKey(mol)] = (MurckoScaffoldSmiles(mol=mol), generator.GetFingerprint(mol))
    return out


def compare(left, right):
    scores = [(a, b, DataStructs.TanimotoSimilarity(x, y), bool(sa and sa == sb))
              for a, (sa, x) in left.items() for b, (sb, y) in right.items()]
    hits = [(a, b) for a, b, t, same in scores if t >= 0.5 or same]
    return dict(exact=len(left.keys() & right.keys()), maximum=max(t for _, _, t, _ in scores),
                shared_scaffold_pairs=sum(s for _, _, _, s in scores),
                similar_pairs=sum(t >= 0.5 for _, _, t, _ in scores),
                affected=[len(set(p[i] for p in hits)) for i in (0, 1)])


def main():
    sets = {}
    for split in ("DEV", "HOLDOUT1", "HOLDOUT2"):
        f = ROOT / "00_workbench/public_blind/scoring" / split / "ligands.csv"
        hashes[split] = hashlib.sha256(f.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
        with f.open(encoding="utf-8-sig") as stream:
            sets[split] = features(r["smiles"] for r in csv.DictReader(stream))
    for name, assay in [("DRD3", "840215"), ("DRD2", "913685"), ("DRD2_alt", "3300162"),
                        ("HTR2A", "5442205"), ("OPRK1", "1030624")]:
        rows = json.loads(checked("CHEMBL" + assay + ".dev").read_text())
        sets[name] = features(r[1] for r in rows.values())
        if sets[name].keys() != rows.keys():
            raise ValueError(name)
    report = {p: structure(p, a, l) for p, a, l in
              [("3PBL", "P35462", "ETQ"), ("6CM4", "P14416", "8NU"),
               ("6A93", "P28223", "8NU"), ("4DJH", "P41145", "JDC")]}
    report["pairs"] = {a + "/" + b: compare(sets[a], sets[b])
                       for a, b in itertools.combinations(sets, 2)}
    report["hashes"] = hashes
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
