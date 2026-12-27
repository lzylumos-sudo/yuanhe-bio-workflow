#!/usr/bin/env python3
import math, csv, sys
from pathlib import Path
from rdkit import Chem, RDLogger
RDLogger.DisableLog('rdApp.*')
from sklearn.metrics import roc_auc_score, average_precision_score
import numpy as np
BASE=Path('/home/star/yuanhe_validate')
TARGETS=sys.argv[1:]

def pdb_atoms(path):
    out=[]
    for l in open(path,errors='ignore'):
        if l.startswith(('ATOM','HETATM')):
            try: x,y,z=float(l[30:38]),float(l[38:46]),float(l[46:54])
            except: continue
            ch=l[21]; rs=int(l[22:26]); rn=l[17:20].strip()
            out.append((ch,rs,rn,x,y,z))
    return out

def contacts(lig_xyz, atoms, cutoff=4.5):
    res=set()
    for ch,rs,rn,x,y,z in atoms:
        for (lx,ly,lz) in lig_xyz:
            if (x-lx)**2+(y-ly)**2+(z-lz)**2 <= cutoff*cutoff:
                res.add((ch,rs,rn)); break
    return res

def sdf_coords(path):
    mols=[]
    for m in Chem.SDMolSupplier(str(path),removeHs=False):
        if m is None: continue
        conf=m.GetConformer(); pts=[tuple(conf.GetAtomPosition(i)) for i in range(m.GetNumAtoms())]
        lid=m.GetProp('ligand_id') if m.HasProp('ligand_id') else m.GetProp('_Name')
        mols.append((lid,pts))
    return mols

for t in TARGETS:
    inp=BASE/'dev_inputs'/t/'input'; meta={r['ligand_id']:r for r in csv.DictReader(open(BASE/'dev_inputs'/t/'selected.csv'))}
    atoms=pdb_atoms(inp/'receptor.pdb')
    crystal=sdf_coords(BASE/'dekois_meta'/t/'ligand.sdf')[0][1]
    ref=contacts(crystal,atoms)
    rows=[]
    for lid,pts in sdf_coords(inp/'poses.sdf'):
        if lid not in meta: continue
        c=contacts(pts,atoms)
        j=len(c&ref)/len(c|ref) if c|ref else 0.0
        rows.append((lid,1 if meta[lid]['label']=='active' else 0,j,len(c),len(ref)))
    y=[r[1] for r in rows]; j=[r[2] for r in rows]
    print(t,'n',len(rows),'pos',sum(y),'ref_contacts',len(ref),'AUC',round(roc_auc_score(y,j),3),'AP',round(average_precision_score(y,j),3),'meanJ active/decoy',round(np.mean([r[2] for r in rows if r[1]]),3),round(np.mean([r[2] for r in rows if not r[1]]),3))
    with open(BASE/f'ref_jaccard_{t}.csv','w',newline='') as f:
        w=csv.writer(f); w.writerow(['ligand_id','label','jaccard','n_pose_contacts','n_ref_contacts']); w.writerows(rows)
