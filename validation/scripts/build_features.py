#!/usr/bin/env python3
"""Build per-compound feature table from ZVSS runs (dev or holdout)."""
import argparse, csv, json, math, sqlite3
from pathlib import Path

FEATURES = {
    'region_contacts_total': ('pose', 'mechanism', 'region_contacts_total'),
    'contact_count': ('pose', 'mechanism', 'contact_count'),
    'polar_contacts': ('pose', 'mechanism', 'polar_contacts'),
    'hydrophobic_contacts': ('pose', 'mechanism', 'hydrophobic_contacts'),
    'hbond_proxy': ('pose', 'mechanism', 'hbond_proxy'),
    'reference_contact_jaccard': ('pose', 'mechanism', 'reference_contact_jaccard'),
    'region_pocket_contacts': ('pose', 'mechanism', 'region_pocket_contacts'),
    'region_pocket_min_distance': ('pose', 'mechanism', 'region_pocket_min_distance'),
    'posebusters_failed': ('pose', 'pose_qa', 'posebusters_failed'),
    'severe_clash_pairs': ('pose', 'pose_qa', 'severe_clash_pairs'),
    'min_receptor_distance': ('pose', 'pose_qa', 'min_receptor_distance'),
    'bond_length_outliers': ('pose', 'pose_qa', 'bond_length_outliers'),
    'formal_charge': ('compound', 'properties', 'formal_charge'),
    'clogp_crippen': ('compound', 'properties', 'clogp_crippen'),
    'tpsa_A2': ('compound', 'properties', 'tpsa_A2'),
    'h_bond_acceptors': ('compound', 'properties', 'h_bond_acceptors'),
    'h_bond_donors': ('compound', 'properties', 'h_bond_donors'),
    'rotatable_bonds': ('compound', 'properties', 'rotatable_bonds'),
    'heavy_atoms': ('compound', 'properties', 'heavy_atoms'),
    'molecular_weight': ('compound', 'properties', 'molecular_weight'),
}

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--manifest',required=True); ap.add_argument('--out',required=True)
    a=ap.parse_args()
    manifest=json.load(open(a.manifest))
    rows=[]
    for item in manifest['targets']:
        target=item['target']; root=Path(item['root']); run=item['run']; selected=Path(item['selected'])
        meta={r['ligand_id']:r for r in csv.DictReader(open(selected))}
        db=sqlite3.connect(str(root/'runtime'/'zvss.sqlite3')); db.row_factory=sqlite3.Row
        comp={r['compound_id']:r['parent_label'] for r in db.execute('select compound_id,parent_label from compound') if r['parent_label'] in meta}
        ranking={e['compound_id']:e for e in json.load(open(root/'runs'/run/'stages'/'scoring'/'summary.json'))['ranking']}
        metrics={}
        for row in db.execute('select scope_type,scope_id,stage,metric,value from assessment where run_id=?',(run,)):
            if row['value'] is not None:
                metrics[(row['scope_type'],row['scope_id'],row['stage'],row['metric'])]=row['value']
        for cid,e in ranking.items():
            if cid not in comp: continue
            pid=e['pose_id']
            rec={'target':target,'compound_id':cid,'ligand_id':comp[cid],
                 'label':'active' if meta[comp[cid]]['label']=='active' else 'decoy',
                 'official_rank':e['rank'],'tier':e['tier'],'tier_num':{'A':4,'B':3,'C':2,'D':1}.get(e['tier'],0),
                 'evidence_score':e['evidence_score'],
                 'affinity':e['raw'].get('affinity'),'mechanism':e['raw'].get('mechanism'),
                 'pose_quality':e['raw'].get('pose_quality'),'strain':e['raw'].get('strain'),
                 'vina_best':meta[comp[cid]].get('best_affinity')}
            for name,(scope,stage,metric) in FEATURES.items():
                if scope=='pose': rec[name]=metrics.get(('pose',pid,stage,metric))
                else: rec[name]=metrics.get(('compound',cid,stage,metric))
            rows.append(rec)
    keys=list(rows[0].keys())
    with open(a.out,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys); w.writeheader(); w.writerows(rows)
    print('targets',len(manifest['targets']),'rows',len(rows),'->',a.out)

if __name__=='__main__': main()
