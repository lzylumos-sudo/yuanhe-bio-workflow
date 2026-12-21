"""Replay numeric admission from the ChEMBL 37 snapshot directory. Binding descriptions and structures need separate review."""
import json, hashlib
from pathlib import Path
from collections import defaultdict
from rdkit import Chem
from rdkit.Chem.MolStandardize.rdMolStandardize import FragmentParent
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles
base = 'https://www.ebi.ac.uk/chembl/api/data/'

manifest = json.loads(Path(__file__).with_name("dev01_sources.json").read_text(encoding="utf8"))

def fetch(url, f):
    p = Path(f)
    b = p.read_bytes()
    if manifest[f] != [url, hashlib.sha256(b).hexdigest()]:
        raise ValueError(f)
    return json.loads(b) if f.endswith('.json') else b

def target(pair):
    acc, pdb = pair.split()
    ids = fetch(base + 'target.json?target_components__accession=' + acc + '&target_type=SINGLE%20PROTEIN', acc + '.json')['targets']
    t, = [v['target_chembl_id'] for v in ids if v['organism'] == 'Homo sapiens']
    print(acc, t, flush=True)
    url = base + 'activity.json?target_chembl_id=' + t + '&standard_type=Ki&assay_type=B&standard_units=nM&standard_relation=%3D&limit=1000&only=activity_id,assay_chembl_id,canonical_smiles,standard_value,document_chembl_id,data_validity_comment,molecule_chembl_id&order_by=activity_id&offset='
    rows = []
    while True:
        v = fetch(url + str(len(rows)), acc + '-' + str(len(rows)) + '.json')
        rows += v['activities']
        if not v['page_meta']['next']:
            break
    if not len(set((x['activity_id'] for x in rows))) == len(rows) == v['page_meta']['total_count']:
        raise ValueError('Incomplete or duplicated activity pages')
    groups = defaultdict(list)
    for r in rows:
        if not r['data_validity_comment'] and r['canonical_smiles'] and (float(r['standard_value'] or 0) > 0):
            groups[r['assay_chembl_id']].append(r)
    good = []
    for a, g in groups.items():
        if min(sum((float(r['standard_value']) <= 100 for r in g)), sum((float(r['standard_value']) >= 1000 for r in g))) < 10:
            continue
        mols = defaultdict(list)
        for r in g:
            m = Chem.MolFromSmiles(r['canonical_smiles'])
            if not m:
                continue
            m = FragmentParent(m)
            Chem.SanitizeMol(m)
            k = Chem.MolToInchiKey(m)
            x = float(r['standard_value'])
            if k:
                mols[k].append((int(x <= 100) if x <= 100 or x >= 1000 else 2, Chem.MolToSmiles(m), MurckoScaffoldSmiles(mol=m)))
        keep = {k: l[0] for k, l in mols.items() if len(set((z[0] for z in l))) == 1 and l[0][0] < 2}
        pos = sum((z[0] for z in keep.values()))
        ns = len({z[2] for z in keep.values() if z[2]})
        if min(pos, len(keep) - pos) < 10 or ns < 8:
            continue
        meta = fetch(base + 'assay/' + a + '.json', a + '.json')
        if meta['confidence_score'] == 9 and meta['relationship_type'] == 'D' and (meta['assay_organism'] == 'Homo sapiens'):
            good.append([len(keep), a, pos, len(keep) - pos, ns, meta['description']])
    good.sort(key=lambda z: (-z[0], z[1]))
    if manifest[acc + '.audit'] != [len(rows), [row[:5] for row in good]]:
        raise ValueError(acc)
    print(acc, len(rows), len(good), flush=True)
    if good:
        fetch('https://www.ebi.ac.uk/pdbe/entry-files/download/' + pdb.lower() + '.cif', pdb + '.cif')
if fetch(base + 'status.json', 'status.json')['chembl_db_version'] != 'ChEMBL_37':
    raise ValueError('Version mismatch')
for pair in ['P35462 3PBL', 'P14416 6CM4', 'P35367 3RZE', 'P28223 6A93', 'P41145 4DJH', 'P08588 7BVQ']:
    target(pair)
