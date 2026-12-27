import argparse, csv, hashlib, json, random, shutil
from pathlib import Path
from rdkit import Chem, RDLogger
RDLogger.DisableLog('rdApp.*')

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--target',required=True)
    ap.add_argument('--dock',required=True)
    ap.add_argument('--bench',required=True)
    ap.add_argument('--out',required=True)
    ap.add_argument('--n-decoys',type=int,default=400)
    args=ap.parse_args()
    dock=Path(args.dock); bench=Path(args.bench); out=Path(args.out); out.mkdir(parents=True,exist_ok=True)
    rows=list(csv.DictReader(open(dock/'docking_metadata.csv')))
    act=[r for r in rows if r['label']=='active' and r['status']=='ok']
    dec=[r for r in rows if r['label']=='decoy' and r['status']=='ok']
    dec.sort(key=lambda r:r['smiles'])
    seed=int(hashlib.sha256(('DEKOIS2.0|'+args.target+'|20261225').encode()).hexdigest()[:8],16)
    if args.n_decoys < len(dec):
        dec=random.Random(seed).sample(dec,args.n_decoys)
    keep={r['ligand_id'] for r in act+dec}
    inp=out/'input'; inp.mkdir(exist_ok=True)
    # Keep the single best-ranked Vina pose per compound (pre-registered v1.1).
    best={}
    for mol in Chem.SDMolSupplier(str(dock/'poses.sdf'),removeHs=False):
        if mol is None: continue
        lid=mol.GetProp('ligand_id') if mol.HasProp('ligand_id') else mol.GetProp('_Name')
        if lid not in keep: continue
        aff=float(mol.GetProp('vina_affinity_kcal_mol'))
        if lid not in best or aff < best[lid][0]:
            best[lid]=(aff, Chem.Mol(mol))
    n=0
    with Chem.SDWriter(str(inp/'poses.sdf')) as w:
        for lid in sorted(best):
            w.write(best[lid][1]); n+=1
    rec=next(p for p in bench.glob('*.pdb') if not p.name.startswith('._'))
    shutil.copyfile(rec, inp/'receptor.pdb')
    shutil.copyfile(dock/'box.json', inp/'box.json')
    with open(out/'selected.csv','w',newline='') as f:
        fields=['ligand_id','label','smiles','status','best_affinity','n_poses','n_torsions','error']
        wr=csv.DictWriter(f,fieldnames=fields); wr.writeheader()
        for r in sorted(act+dec,key=lambda r:r['ligand_id']): wr.writerow(r)
    json.dump({'target':args.target,'n_actives':len(act),'n_decoys':len(dec),'decoy_seed':seed,'poses':n}, open(out/'selection.json','w'),indent=1)
    print(args.target,'actives',len(act),'decoys',len(dec),'poses',n,flush=True)

if __name__=='__main__': main()
