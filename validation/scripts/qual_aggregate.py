#!/usr/bin/env python3
import argparse, json, glob, math
from pathlib import Path
import numpy as np
from scipy.stats import wilcoxon
ap=argparse.ArgumentParser(); ap.add_argument('--dir',required=True); ap.add_argument('--out',required=True); ap.add_argument('--n-boot',type=int,default=20000); ap.add_argument('--seed',type=int,default=20261225)
a=ap.parse_args(); data=[]
for p in sorted(glob.glob(str(Path(a.dir)/'*_qual_eval.json'))):
    data.append(json.load(open(p)))
out={'n_targets':len(data),'targets':[d['target'] for d in data],'per_target':data}
rng=np.random.default_rng(a.seed)
def boot(delta):
    delta=np.asarray(delta,float); idx=rng.integers(0,len(delta),size=(a.n_boot,len(delta)))
    means=delta[idx].mean(axis=1)
    return {'n':len(delta),'mean':float(delta.mean()),'ci95':[float(np.percentile(means,2.5)),float(np.percentile(means,97.5))],'win_rate':float((delta>0).mean()),'wilcoxon_p':float(wilcoxon(delta).pvalue) if len(delta)>5 and np.any(delta!=0) else None}
macro={}
macro['precision_A']=float(np.mean([d['tierA']['precision'] for d in data]))
macro['recall_A']=float(np.mean([d['tierA']['recall'] for d in data]))
macro['prior']=float(np.mean([d['prior'] for d in data]))
macro['precision_A_minus_prior']=boot([d['tierA']['precision']-d['prior'] for d in data])
for R in ['0.8','0.9','0.95']:
    ach=[d for d in data if d['recall_'+R]['tierA_filter']['achievable']]
    not_ach=[d['target'] for d in data if not d['recall_'+R]['tierA_filter']['achievable']]
    key='R'+R.replace('.','')
    macro[key]={'n_achievable':len(ach),'not_achievable':not_ach,
                'vina_fp_mean':float(np.mean([d['recall_'+R]['vina']['decoys'] for d in ach])) if ach else None,
                'filter_fp_mean':float(np.mean([d['recall_'+R]['tierA_filter']['decoys'] for d in ach])) if ach else None,
                'delta_fp':boot([d['recall_'+R]['tierA_filter']['decoys']-d['recall_'+R]['vina']['decoys'] for d in ach]) if ach else None,
                'delta_n':boot([d['recall_'+R]['tierA_filter']['n']-d['recall_'+R]['vina']['n'] for d in ach]) if ach else None}
for k in ['p20','p10pct']:
    macro['topk_'+k]={'vina_precision':float(np.mean([d['topk_vina'][k]['precision'] for d in data])),
                      'official_precision':float(np.mean([d['topk_official'][k]['precision'] for d in data])),
                      'vina_recall':float(np.mean([d['topk_vina'][k]['recall'] for d in data])),
                      'official_recall':float(np.mean([d['topk_official'][k]['recall'] for d in data]))}
out['macro']=macro
Path(a.out).write_text(json.dumps(out,indent=1)); print(json.dumps({'n':len(data),'macro':macro},indent=1))
