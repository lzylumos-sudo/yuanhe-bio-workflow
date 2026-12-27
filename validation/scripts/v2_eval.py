#!/usr/bin/env python3
import argparse, csv, json, math
from pathlib import Path
from rdkit import Chem, RDLogger
RDLogger.DisableLog('rdApp.*')
import numpy as np
from scipy.stats import rankdata
from sklearn.metrics import roc_auc_score, average_precision_score

def pdb_atoms(path):
    out=[]
    for l in open(path,errors='ignore'):
        if l.startswith(('ATOM','HETATM')):
            try: x,y,z=float(l[30:38]),float(l[38:46]),float(l[46:54])
            except: continue
            out.append((l[21],int(l[22:26]),l[17:20].strip(),x,y,z))
    return out
def contacts(xyz, atoms, cutoff=4.5):
    res=set()
    for ch,rs,rn,x,y,z in atoms:
        for lx,ly,lz in xyz:
            if (x-lx)**2+(y-ly)**2+(z-lz)**2<=cutoff*cutoff:
                res.add((ch,rs,rn)); break
    return res
def mol_xyz(m):
    c=m.GetConformer(); return [(c.GetAtomPosition(i).x,c.GetAtomPosition(i).y,c.GetAtomPosition(i).z) for i in range(m.GetNumAtoms())]
def ef(y,s,frac):
    k=max(1,math.ceil(frac*len(y))); o=np.argsort(-np.asarray(s),kind='mergesort')[:k]
    return y[o].mean()/y.mean() if y.mean()>0 else float('nan')
def metrics(y,s):
    return {'auc':roc_auc_score(y,s),'ap':average_precision_score(y,s),'ef1':ef(y,s,.01),'ef10':ef(y,s,.10)}

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--target',required=True); ap.add_argument('--input',required=True); ap.add_argument('--selected',required=True); ap.add_argument('--bench',required=True); ap.add_argument('--out',required=True)
    a=ap.parse_args(); inp=Path(a.input); bench=Path(a.bench)
    meta={r['ligand_id']:r for r in csv.DictReader(open(a.selected))}
    receptor=pdb_atoms(inp/'receptor.pdb')
    crystal=list(Chem.SDMolSupplier(str(bench/'ligand.sdf'),removeHs=False))[0]
    ref=contacts(mol_xyz(crystal),receptor)
    rows=[]
    for m in Chem.SDMolSupplier(str(inp/'poses.sdf'),removeHs=False):
        if m is None: continue
        lid=m.GetProp('ligand_id') if m.HasProp('ligand_id') else m.GetProp('_Name')
        if lid not in meta: continue
        c=contacts(mol_xyz(m),receptor)
        j=len(c&ref)/len(c|ref) if (c|ref) else 0.0
        rows.append((lid,1 if meta[lid]['label']=='active' else 0,j,float(meta[lid]['best_affinity'])))
    y=np.array([r[1] for r in rows]); j=np.array([r[2] for r in rows]); v=-np.array([r[3] for r in rows])
    rj=rankdata(j)/len(j); rv=rankdata(v)/len(v); v2=(2*rj+rv)/3
    out={'target':a.target,'n':len(rows),'positives':int(y.sum()),'ref_contacts':len(ref),
         'vina':metrics(y,v),'jaccard':metrics(y,j),'v2':metrics(y,v2)}
    Path(a.out).write_text(json.dumps(out,indent=1)); print(json.dumps(out,indent=1))
if __name__=='__main__': main()
