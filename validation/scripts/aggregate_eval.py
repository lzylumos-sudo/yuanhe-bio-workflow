#!/usr/bin/env python3
"""Aggregate per-target eval JSONs: macro metrics, paired target bootstrap, win rate, Wilcoxon."""
import argparse, json, math
from pathlib import Path
import numpy as np
from scipy.stats import wilcoxon

KEYS = ['vina','official_rank','evidence','tier','tier_score','affinity','mechanism','pose_quality']
METRICS = ['auc','ap','ef1','ef10']

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--evals',nargs='+',required=True); ap.add_argument('--out',required=True)
    ap.add_argument('--seed',type=int,default=20261225); ap.add_argument('--n-boot',type=int,default=20000)
    a=ap.parse_args()
    data={}
    for f in a.evals:
        d=json.load(open(f)); data[d['target']]=d
    targets=sorted(data)
    rows=[]
    for t in targets:
        d=data[t]; row={'target':t}
        for k in KEYS:
            for m in METRICS:
                row[f'{k}_{m}']=d.get(k,{}).get(m) if d.get(k) else None
        rows.append(row)
    # macro means
    macro={}
    for k in KEYS:
        for m in METRICS:
            vals=[data[t].get(k,{}).get(m) for t in targets if data[t].get(k) and data[t][k].get(m) is not None]
            macro[f'{k}_{m}']=float(np.mean(vals)) if vals else None
    # paired target bootstrap for vina vs official_rank
    rng=np.random.default_rng(a.seed)
    boot={}
    for m in METRICS:
        d=[data[t]['official_rank'][m]-data[t]['vina'][m] for t in targets if data[t].get('official_rank') and data[t].get('vina') and data[t]['official_rank'].get(m) is not None and data[t]['vina'].get(m) is not None]
        if len(d)<2: continue
        d=np.array(d); idx=rng.integers(0,len(d),size=(a.n_boot,len(d)))
        means=d[idx].mean(axis=1)
        boot[m]={'mean_delta':float(d.mean()),'ci95':[float(np.percentile(means,2.5)),float(np.percentile(means,97.5))],
                 'win_rate':float((d>0).mean()),'n':int(len(d))}
        try: boot[m]['wilcoxon_p']=float(wilcoxon(d).pvalue)
        except Exception: boot[m]['wilcoxon_p']=None
    out={'targets':targets,'n_targets':len(targets),'per_target':rows,'macro':macro,'paired_bootstrap':boot}
    Path(a.out).write_text(json.dumps(out,indent=1))
    print(json.dumps({k:out[k] for k in ['n_targets','macro','paired_bootstrap']},indent=1)[:4000])

if __name__=='__main__': main()
