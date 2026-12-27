#!/usr/bin/env python3
"""Evaluate one target: Vina vs ZVSS evidence ranking, plus component ablations."""
import argparse, csv, json, math, sqlite3
from pathlib import Path
import numpy as np
from sklearn.metrics import roc_auc_score, average_precision_score

def ef_at(scores, labels, frac):
    n=len(scores); k=max(1, int(math.ceil(n*frac)))
    order=sorted(range(n), key=lambda i:(-scores[i], i))
    hits=sum(labels[i] for i in order[:k])
    prevalence=sum(labels)/n
    return (hits/k)/prevalence if prevalence>0 else float('nan')

def metrics(scores, labels):
    pairs=[(s,l) for s,l in zip(scores,labels) if s is not None and math.isfinite(s)]
    if len(pairs)<2 or len({l for _,l in pairs})<2: return None
    s=[p[0] for p in pairs]; l=[p[1] for p in pairs]
    return {'n':len(s),'positives':sum(l),'auc':roc_auc_score(l,s),'ap':average_precision_score(l,s),
            'ef1':ef_at(s,l,0.01),'ef10':ef_at(s,l,0.10)}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--root',required=True); ap.add_argument('--run',required=True)
    ap.add_argument('--selected',required=True); ap.add_argument('--out',required=True)
    a=ap.parse_args()
    root=Path(a.root); run=root/'runs'/a.run
    meta={r['ligand_id']:r for r in csv.DictReader(open(a.selected))}
    con=sqlite3.connect(str(root/'runtime'/'zvss.sqlite3'))
    rows=con.execute('select compound_id,parent_label from compound').fetchall()
    cmap={cid:parent for cid,parent in rows if parent in meta}
    ranking=json.load(open(run/'stages'/'scoring'/'summary.json'))['ranking']
    entries={e['compound_id']:e for e in ranking}
    ids=[cid for cid in entries if cid in cmap]
    labels=[1 if meta[cmap[cid]]['label']=='active' else 0 for cid in ids]
    def rank_scores(key):
        vals=[]; 
        for cid in ids:
            e=entries[cid]
            if key=='vina':
                vals.append(-float(meta[cmap[cid]]['best_affinity']))
            elif key=='evidence': vals.append(float(e['evidence_score']))
            elif key=='official_rank': vals.append(-float(e['rank']))
            elif key=='tier': vals.append({'A':4,'B':3,'C':2,'D':1}.get(e['tier'],0))
            elif key=='tier_score': vals.append({'A':4,'B':3,'C':2,'D':1}.get(e['tier'],0)*10+float(e['evidence_score']))
            else: vals.append(e['components'].get(key))
        return vals
    out={'target':a.run,'n_compounds':len(ids),'positives':sum(labels)}
    for key in ['vina','official_rank','evidence','tier','tier_score','affinity','mechanism','pose_quality']:
        out[key]=metrics(rank_scores(key),labels)
    out['tiers']={t:sum(1 for cid in ids if entries[cid]['tier']==t) for t in 'ABCD'}
    out['mean_affinity']={lab:float(np.mean([float(meta[cmap[cid]]['best_affinity']) for cid,l in zip(ids,labels) if l==lab])) for lab in (0,1) if any(l==lab for l in labels)}
    Path(a.out).write_text(json.dumps(out,indent=1))
    print(json.dumps(out,indent=1))

if __name__=='__main__': main()
