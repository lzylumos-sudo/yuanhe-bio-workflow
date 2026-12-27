#!/usr/bin/env python3
import argparse, csv, json, math, sqlite3
from pathlib import Path
import numpy as np

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--root',required=True); ap.add_argument('--run',required=True); ap.add_argument('--selected',required=True); ap.add_argument('--out',required=True)
    a=ap.parse_args(); root=Path(a.root); run=root/'runs'/a.run
    meta={r['ligand_id']:r for r in csv.DictReader(open(a.selected))}
    con=sqlite3.connect(str(root/'runtime'/'zvss.sqlite3'))
    rows=con.execute('select compound_id,parent_label from compound').fetchall()
    cmap={cid:parent for cid,parent in rows if parent in meta}
    ranking=json.load(open(run/'stages'/'scoring'/'summary.json'))['ranking']
    entries={e['compound_id']:e for e in ranking}
    ids=[cid for cid in entries if cid in cmap]
    labels=[1 if meta[cmap[cid]]['label']=='active' else 0 for cid in ids]
    aff=[-float(meta[cmap[cid]]['best_affinity']) for cid in ids]  # higher is better
    tiers=[entries[cid]['tier'] for cid in ids]
    official=[-float(entries[cid]['rank']) for cid in ids]
    n=len(ids); positives=sum(labels); prior=positives/n
    tierA=[t=='A' for t in tiers]
    tp=sum(1 for l,a in zip(labels,tierA) if l and a); fp=sum(1 for l,a in zip(labels,tierA) if (not l) and a)
    precision=tp/(tp+fp) if tp+fp else float('nan'); recall=tp/positives if positives else float('nan')
    def topk(scores,k):
        order=sorted(range(n),key=lambda i:(-scores[i],i))[:k]
        hits=sum(labels[i] for i in order)
        return {'k':k,'hits':hits,'precision':hits/k,'recall':hits/positives if positives else float('nan')}
    k20=min(20,n); k10=max(1,math.ceil(0.1*n))
    def at_recall(scores,R):
        need=math.ceil(R*positives); seen=0; decoys=0; total=0
        for i in sorted(range(n),key=lambda i:(-scores[i],i)):
            total+=1
            if labels[i]: seen+=1
            else: decoys+=1
            if seen>=need: return {'achievable':True,'n':total,'decoys':decoys,'actives':seen}
        return {'achievable':False,'n':total,'decoys':decoys,'actives':seen,'max_recall':seen/positives}
    def filtered(R):
        need=math.ceil(R*positives); seen=0; decoys=0; total=0
        for i in sorted(range(n),key=lambda i:(-aff[i],i)):
            if not tierA[i]: continue
            total+=1
            if labels[i]: seen+=1
            else: decoys+=1
            if seen>=need: return {'achievable':True,'n':total,'decoys':decoys,'actives':seen}
        return {'achievable':False,'n':total,'decoys':decoys,'actives':seen,'max_recall':seen/positives}
    out={'target':a.run,'n':n,'positives':positives,'prior':prior,'tierA':{'n':sum(tierA),'tp':tp,'fp':fp,'precision':precision,'recall':recall},
         'topk_vina':{'p20':topk(aff,k20),'p10pct':topk(aff,k10)},'topk_official':{'p20':topk(official,k20),'p10pct':topk(official,k10)}}
    for R in [0.8,0.9,0.95]:
        out[f'recall_{R}']={'vina':at_recall(aff,R),'tierA_filter':filtered(R),'not_achievable':(not filtered(R)['achievable'])}
    Path(a.out).write_text(json.dumps(out,indent=1)); print(json.dumps(out,indent=1))
if __name__=='__main__': main()
