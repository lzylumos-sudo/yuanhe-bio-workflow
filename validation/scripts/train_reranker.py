#!/usr/bin/env python3
"""Leave-one-target-out evaluation of a pose-evidence reranker (no ligand property features)."""
import argparse, json
import pandas as pd, numpy as np
from scipy.stats import rankdata
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, average_precision_score
import math

# Pose/evidence features only. Deliberately excludes formal charge, logP, TPSA, HBA/HBD,
# heavy atoms, rotatable bonds, MW (these differ between actives and decoys in the benchmark).
FEATURES = [
    'affinity','mechanism','pose_quality','strain','tier_num',
    'region_contacts_total','contact_count','polar_contacts','hydrophobic_contacts',
    'hbond_proxy','reference_contact_jaccard','region_pocket_contacts',
    'region_pocket_min_distance','posebusters_failed','severe_clash_pairs',
    'min_receptor_distance','bond_length_outliers',
]

def ef10(y, score):
    y=np.asarray(y); score=np.asarray(score)
    k=max(1,math.ceil(0.1*len(y)))
    order=np.argsort(-score, kind='mergesort')[:k]
    return (y[order].mean())/(y.mean()) if y.mean()>0 else float('nan')

def target_rank(df):
    d=df.copy()
    for f in FEATURES:
        d[f]=d.groupby('target')[f].transform(lambda s: rankdata(pd.to_numeric(s,errors='coerce').fillna(s.median()), method='average')/len(s))
    return d.fillna(0.5)

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--features',required=True); ap.add_argument('--out',required=True)
    a=ap.parse_args()
    df=pd.read_csv(a.features)
    df=target_rank(df)
    targets=sorted(df.target.unique())
    rows=[]
    for test in targets:
        tr=df[df.target!=test]; te=df[df.target==test]
        X=tr[FEATURES].values; y=(tr.label=='active').astype(int).values
        clf=LogisticRegression(max_iter=5000, C=0.2, class_weight='balanced')
        clf.fit(X,y)
        p=clf.predict_proba(te[FEATURES].values)[:,1]
        yt=(te.label=='active').astype(int).values
        rows.append({'test':test,'auc':roc_auc_score(yt,p),'ap':average_precision_score(yt,p),'ef10':ef10(yt,p),
                     'vina_auc':roc_auc_score(yt,-te.vina_best.astype(float).values),
                     'vina_ap':average_precision_score(yt,-te.vina_best.astype(float).values),
                     'official_auc':roc_auc_score(yt,-te.official_rank.astype(float).values),
                     'official_ap':average_precision_score(yt,-te.official_rank.astype(float).values)})
        print(test, {k:round(v,3) for k,v in rows[-1].items() if k!='test'})
    out=pd.DataFrame(rows)
    summary={k:float(out[k].mean()) for k in ['auc','ap','ef10','vina_auc','vina_ap','official_auc','official_ap']}
    print('MACRO',summary)
    # fit final on all dev
    clf=LogisticRegression(max_iter=5000, C=0.2, class_weight='balanced')
    clf.fit(df[FEATURES].values,(df.label=='active').astype(int).values)
    json.dump({'features':FEATURES,'coefficients':dict(zip(FEATURES,clf.coef_[0].tolist())),'intercept':float(clf.intercept_[0]),'loto':rows,'macro':summary},
              open(a.out,'w'),indent=1)

if __name__=='__main__': main()
