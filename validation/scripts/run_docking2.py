#!/usr/bin/env python3
"""Dock a DEKOIS 2.0 target with official Vina 1.2.7. Deduplicate compounds by canonical SMILES."""
import argparse, csv, gzip, json, os, sys, shutil, subprocess, time, hashlib, random
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed

REPO = Path('/home/star/yuanhe_validate/yuanhe-bio-course')
sys.path.insert(0, str(REPO/'02_docking/src'))
from rdkit import Chem, RDLogger
from sbvs2.docking.pdbqt import receptor_to_pdbqt, ligand_to_pdbqt
from sbvs2.docking.vina_official import export_sdf
from sbvs2.docking.run_vina import parse_vina_pdbqt
from sbvs2.docking.box import box_from_reference
RDLogger.DisableLog('rdApp.*')
VINA = '/home/star/yuanhe_validate/vina'

def read_mols(path):
    opener = gzip.open if str(path).endswith(('.gz', '.sdfgz', '.sdf.gz')) else open
    return [m for m in Chem.ForwardSDMolSupplier(opener(path, 'rb'), removeHs=False, sanitize=True)]

def canonical(m):
    m2 = Chem.RemoveHs(m)
    return Chem.MolToSmiles(m2, isomericSmiles=True)

def unique_first(mols):
    seen = set(); out = []
    for m in mols:
        if m is None: continue
        try: s = canonical(m)
        except Exception: continue
        if s in seen: continue
        seen.add(s); out.append(m)
    return out

def worker(task):
    lid, label, molblock, smi, workdir, rec_pdbqt, box, seed = task
    workdir = Path(workdir); workdir.mkdir(parents=True, exist_ok=True)
    lig_sdf = workdir/'lig.sdf'; lig_sdf.write_text(molblock)
    out = {'ligand_id': lid, 'label': label, 'smiles': smi, 'status': 'failed', 'error': ''}
    try:
        mols = list(Chem.SDMolSupplier(str(lig_sdf), removeHs=False))
        if not mols or mols[0] is None: raise ValueError('SDF parse failed')
        mol = mols[0]
        mh = Chem.AddHs(mol, addCoords=True)
        if mh.GetNumConformers() == 0: raise ValueError('no 3D conformer')
        text, mapping = ligand_to_pdbqt(mh, 0)
        (workdir/'lig.pdbqt').write_text(text)
        vout = workdir/'poses.pdbqt'
        argv = [VINA, '--receptor', rec_pdbqt, '--ligand', str(workdir/'lig.pdbqt'),
                '--center_x', str(box[0]), '--center_y', str(box[1]), '--center_z', str(box[2]),
                '--size_x', str(box[3]), '--size_y', str(box[4]), '--size_z', str(box[5]),
                '--exhaustiveness', '8', '--num_modes', '9', '--energy_range', '3.0',
                '--seed', str(seed), '--cpu', '1', '--out', str(vout)]
        r = subprocess.run(argv, capture_output=True, text=True, timeout=1800)
        (workdir/'vina.stdout').write_text(r.stdout)
        (workdir/'vina.stderr').write_text(r.stderr)
        if r.returncode != 0 or not vout.is_file() or vout.stat().st_size == 0:
            raise ValueError(f'Vina rc={r.returncode} {(r.stderr or r.stdout)[-300:]}')
        rows = parse_vina_pdbqt(vout.read_text())
        if not rows: raise ValueError('no Vina poses')
        export_sdf(vout, mh, workdir/'poses.sdf', rows)
        out.update(status='ok', best_affinity=min(float(x['vina_affinity']) for x in rows),
                   n_poses=len(rows), n_torsions=mapping.get('n_torsions'))
    except Exception as exc:
        out.update(status='failed', error=f'{type(exc).__name__}: {exc}')
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--target', required=True)
    ap.add_argument('--bench', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--seed', type=int, default=17)
    ap.add_argument('--workers', type=int, default=80)
    ap.add_argument('--n-decoys', type=int, default=400)
    args = ap.parse_args()
    bench = Path(args.bench); out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    ref = list(Chem.SDMolSupplier(str(bench/'ligand.sdf'), removeHs=False))[0]
    box = box_from_reference([tuple(p) for p in ref.GetConformer().GetPositions()], pad=5.0)
    size = [max(14.0, float(s)) for s in box.size]
    box6 = [float(box.center[0]), float(box.center[1]), float(box.center[2]), *size]
    rec_pdb = bench/'receptor.pdb'
    if not rec_pdb.exists():
        cands = sorted(p for p in bench.glob('*.pdb') if not p.name.startswith('._'))
        if not cands: raise FileNotFoundError('receptor pdb not found in ' + str(bench))
        rec_pdb = cands[0]
    rec = receptor_to_pdbqt(rec_pdb, out/'receptor')
    actives = unique_first(read_mols(bench/'actives.sdf'))
    decoys = unique_first(read_mols(bench/'decoys.sdfgz'))
    active_smiles = {canonical(m) for m in actives}
    decoys = [m for m in decoys if canonical(m) not in active_smiles]
    actives = sorted(actives, key=canonical)
    decoys = sorted(decoys, key=canonical)
    seed_decoy = int(hashlib.sha256(('DEKOIS2.0|' + args.target + '|20261225').encode()).hexdigest()[:8], 16)
    if args.n_decoys and args.n_decoys < len(decoys):
        decoys = random.Random(seed_decoy).sample(decoys, args.n_decoys)
    (out/'selection.json').write_text(json.dumps({'target': args.target, 'n_actives': len(actives), 'n_decoys': len(decoys), 'decoy_seed': seed_decoy, 'n_decoys_requested': args.n_decoys}, indent=1))
    tasks = []
    for i, m in enumerate(actives):
        lid = f'A{i:04d}'
        tasks.append((lid, 'active', Chem.MolToMolBlock(m), canonical(m), str(out/'work'/lid), str(rec), box6, args.seed))
    for i, m in enumerate(decoys):
        lid = f'D{i:04d}'
        tasks.append((lid, 'decoy', Chem.MolToMolBlock(m), canonical(m), str(out/'work'/lid), str(rec), box6, args.seed))
    print(f'target={args.target} actives={len(actives)} decoys={len(decoys)} tasks={len(tasks)} workers={args.workers}', flush=True)
    results = []
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(worker, t) for t in tasks]
        for k, f in enumerate(as_completed(futs), 1):
            results.append(f.result())
            if k % 100 == 0 or k == len(futs):
                print(f'{k}/{len(futs)} elapsed={time.time()-t0:.0f}s ok={sum(x["status"]=="ok" for x in results)}', flush=True)
    merged = out/'poses.sdf'; n_records = 0
    with Chem.SDWriter(str(merged)) as w:
        for r in sorted(results, key=lambda x: x['ligand_id']):
            p = out/'work'/r['ligand_id']/'poses.sdf'
            if r['status'] != 'ok' or not p.is_file(): continue
            for mol in Chem.SDMolSupplier(str(p), removeHs=False):
                if mol is None: continue
                mol.SetProp('_Name', r['ligand_id'])
                mol.SetProp('ligand_id', r['ligand_id'])
                mol.SetProp('label', r['label'])
                mol.SetProp('source_smiles', r['smiles'])
                w.write(mol); n_records += 1
    with open(out/'docking_metadata.csv', 'w', newline='') as f:
        fields = ['ligand_id','label','smiles','status','best_affinity','n_poses','n_torsions','error']
        wr = csv.DictWriter(f, fieldnames=fields); wr.writeheader()
        for r in sorted(results, key=lambda x: x['ligand_id']):
            wr.writerow({k: r.get(k, '') for k in fields})
    print(f'merged records={n_records} ok={sum(x["status"]=="ok" for x in results)}/{len(results)}', flush=True)
    inp = out/'input'; inp.mkdir(exist_ok=True)
    shutil.copyfile(merged, inp/'poses.sdf')
    rec_copy = bench/'receptor.pdb'
    if not rec_copy.exists():
        rec_copy = sorted(p for p in bench.glob('*.pdb') if not p.name.startswith('._'))[0]
    shutil.copyfile(rec_copy, inp/'receptor.pdb')
    (inp/'box.json').write_text(json.dumps({'center': box6[:3], 'size': box6[3:], 'units':'angstrom', 'method':'crystal_ligand_padding_5A_min14'}, indent=1))
    (out/'box.json').write_text(json.dumps({'center': box6[:3], 'size': box6[3:], 'units':'angstrom', 'method':'crystal_ligand_padding_5A_min14'}, indent=1))

if __name__ == '__main__':
    main()
