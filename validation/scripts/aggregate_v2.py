#!/usr/bin/env python3
import argparse, json, glob, math
from pathlib import Path
import numpy as np
from scipy.stats import wilcoxon
ap=argparse.ArgumentParser(); ap.add_argument('--dir',required=True); ap.add_argument('--out',required=True); ap.add_argument('--n-boot',type=int,default=20000); ap.add_argument('--seed',type=int,default=20261225)
a=ap.parse_args(); data=[]
for p in sorted(glob.glob(str(Path(a.dir)/'*/eval_v2.json'))):
    d=json.load(open(p)); data.append(d)
targets=[d['target'] for d in data]
out={'n_targets':len(data),'targets':targets,'per_target':data}
macro={}
for k in ['vina','jaccard','v2']:
    for m in ['auc','ap','ef1','ef10']:
        macro[f'{k}_{m}']=float(np.mean([d[k][m] for d in data]))
out['macro']=macro
rng=np.random.default_rng(a.seed); boot={}
for m in ['auc','ap','ef1','ef10']:
    delta=np.array([d['v2'][m]-d['vina'][m] for d in data])
    idx=rng.integers(0,len(delta),size=(a.n_boot,len(delta)))
    means=delta[idx].mean(axis=1)
    boot[m]={'n':len(delta),'mean_delta':float(delta.mean()),'ci95':[float(np.percentile(means,2.5)),float(np.percentile(means,97.5))],'win_rate':float((delta>0).mean())}
    try: boot[m]['wilcoxon_p']=float(wilcoxon(delta).pvalue)
    except Exception: boot[m]['wilcoxon_p']=None
out['paired_bootstrap']=boot
Path(a.out).write_text(json.dumps(out,indent=1)); print(json.dumps({'n':len(data),'macro':macro,'paired_bootstrap':boot},indent=1))
