"""Score a frozen public membrane panel with Vina and the native ZVSS screening stages."""
import argparse
import collections
import concurrent.futures
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time

from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import AllChem, rdFingerprintGenerator
import yaml

PROTOCOL_FILE = Path(__file__).with_name('blind_protocol.json')
P = json.loads(PROTOCOL_FILE.read_bytes())
V = P['vina']

def digest(path):
    with path.open('rb') as f:
        h = hashlib.sha256()
        while block := f.read(1024 * 1024):
            h.update(block)
        return h.hexdigest()

def write_json(path, obj):
    temporary = path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(obj, indent=2, allow_nan=False)+'\n')
    temporary.replace(path)

def ligands(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f)
        if reader.fieldnames != ['blind_id','smiles']:
            raise ValueError('Expected exactly blind_id,smiles')
        rows = list(reader)
    ids = [r['blind_id'] for r in rows]
    if not ids or len(set(ids)) != len(ids) or any(not re.fullmatch(r'[A-Za-z0-9_-]{1,96}', i) for i in ids):
        raise ValueError('Missing, repeated or invalid blind identifiers')
    return sorted(rows, key=lambda r:r['blind_id'])

def dock(spec):
    from sbvs2.docking.pdbqt import ligand_to_pdbqt
    from sbvs2.docking.protocol import Protocol
    from sbvs2.docking.run_vina import parse_vina_pdbqt
    from sbvs2.docking.vina_official import export_sdf
    row, ref_smiles, exe, receptor, box, out = spec
    bid = row['blind_id']; directory = out/'jobs'/bid
    directory.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    result = dict(blind_id=bid, status='ligand_failed', heavy_atoms=None, reference_similarity=None,
                  vina_best=None, pose_count=0, pose_sdf_sha256=None, error='')
    try:
        mol = Chem.MolFromSmiles(row['smiles'])
        if mol is None or len(Chem.GetMolFrags(mol)) != 1:
            raise ValueError('A single sanitized connected candidate is required')
        result['heavy_atoms'] = mol.GetNumHeavyAtoms()
        fp = rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
        result['reference_similarity'] = DataStructs.TanimotoSimilarity(fp.GetFingerprint(mol),fp.GetFingerprint(Chem.MolFromSmiles(ref_smiles)))
        mol = Chem.AddHs(mol); mol.SetProp('_Name',bid)
        embed = AllChem.ETKDGv3();embed.randomSeed=17;embed.numThreads=1
        if AllChem.EmbedMolecule(mol,embed) != 0:
            raise ValueError('ETKDGv3 did not produce a conformer')
        if AllChem.MMFFHasAllMoleculeParams(mol):
            result['forcefield']='MMFF94';opt=AllChem.MMFFOptimizeMolecule(mol,maxIters=300)
        else:
            if not AllChem.UFFHasAllMoleculeParams(mol):raise ValueError('No supported ligand forcefield')
            result['forcefield']='UFF';opt=AllChem.UFFOptimizeMolecule(mol,maxIters=300)
        if opt<0 or not all(math.isfinite(v) for xyz in mol.GetConformer().GetPositions() for v in xyz):raise ValueError('Invalid optimized coordinates')
        result['minimization_status']=opt
        ligand = directory/'ligand.pdbqt';prepared,_ = ligand_to_pdbqt(mol,0);ligand.write_text(prepared)
        proto=Protocol('blind-v1','vina',V['exhaustiveness'],V['num_modes'],(V['seed'],),'none',energy_range=V['energy_range_kcal_mol'])
        raw=directory/'poses.pdbqt'; argv=[exe,*proto.vina_args(str(receptor),str(ligand),box,V['seed'],str(raw)),'--cpu',str(V['cpu_per_ligand'])]
        result['status']='vina_failed';result['argv']=argv
        with (directory/'vina.log').open('w') as log:
            subprocess.run(argv,stdout=log,stderr=subprocess.STDOUT,timeout=V['timeout_seconds'],check=True)
        modes=parse_vina_pdbqt(raw.read_text())
        scores=[float(mode['vina_affinity']) for mode in modes]
        if not scores or not all(math.isfinite(v) for v in scores):raise ValueError('Invalid Vina score list')
        result.update(vina_best=min(scores),mode_scores=scores,pose_count=len(scores),status='pose_export_failed')
        staged=directory/'poses.sdf'; export_sdf(raw,mol,staged,modes)
        final=out/'poses'/(bid+'.sdf');staged.rename(final)
        result.update(status='docked',pose_sdf_sha256=digest(final))
    except Exception as exc:
        result['error']=f'{type(exc).__name__}: {exc}'
    result['elapsed_seconds']=round(time.monotonic()-start,3);write_json(directory/'result.json',result)
    return result

def membrane_profile(repo, work, pdb, target, inputs):
    profile=yaml.safe_load((repo/'03_virtual_screening/configs/targets/membrane_protein_template.yaml').read_text())
    profile.pop('region',None)
    segments=target['native_residues_observed']
    profile['construct']={'native_range':[min(s[0] for s in segments),max(s[1] for s in segments)],'label_native_offset':0,
                          'observed_native_segments':segments,'note':target.get('native_gap','Deposited native numbering retained.')}
    cfg=target['membrane'];original=inputs/'opm_reference.pdb'
    if digest(original)!=cfg['source_sha256'] or not cfg['source_url']:
        raise ValueError('Public membrane placement source checksum differs')
    if list(cfg['center'])!=[0,0,0] or list(cfg['normal'])!=[0,0,1] or not 0<float(cfg['half_thickness_A'])<50:
        raise ValueError('OPM placed receptor must use the deposited z=0 midplane and positive z-axis')
    # The PPM transfer API checks the two structures' atom identities and rigid fit.
    # The placed reference is extracted independently from the hashed OPM source.
    evidence=work/'orientation';evidence.mkdir();observed=inputs/'receptor.pdb';shutil.copyfile(observed,evidence/'murj.pdb')
    key=lambda line:(line[21:27],line[12:16],line[17:20]); needed={key(line) for line in observed.read_text().splitlines() if line.startswith('ATOM  ')}
    atoms={}
    for line in original.read_text().splitlines():
        if not line.startswith('ATOM  ') or key(line) not in needed:continue
        k=key(line);occ=float(line[54:60].strip() or 0)
        if k not in atoms or occ>atoms[k][0]:atoms[k]=(occ,line[:16]+' '+line[17:])
    if len(atoms)!=len(needed):raise ValueError('Deposited OPM atoms do not cover the frozen receptor')
    placed=evidence/'murjout.pdb';placed.write_text('\n'.join(row[1] for row in atoms.values())+'\nEND\n')
    write_json(evidence/'orientation.json',{'source':cfg['source_url'],'method':'OPM deposited computational placement',
      'input_sha256':digest(observed),'output_sha256':digest(placed),'original_opm_sha256':digest(original),'membrane_half_thickness_A':float(cfg['half_thickness_A'])})
    from zvss.membrane.orientation import transfer
    proof=transfer(evidence,pdb);write_json(evidence/'verified_transfer.json',proof)
    profile.update(target_id=target['target_key'],display_name=target.get('title',target['target_key']),organism=target.get('species',''),uniprot=target.get('accession',''))
    profile['membrane'].update(source=cfg['source_url'],method='OPM deposited computational placement',evidence_dir=str(evidence));return profile

def local_references(inputs, target):
    """Check full native sequence and the SIFTS deposition before opening a scoring run."""
    accession=target['accession']
    pdb_id=target['pdb_id'].lower()
    if not re.fullmatch('[A-Z0-9]{6,10}',accession) or not re.fullmatch('[0-9a-z]{4}',pdb_id):
        raise ValueError('Invalid receptor reference accession')
    fasta=inputs/(accession+'.fasta');cif=inputs/(pdb_id+'_updated.cif')
    record=json.loads((inputs/'sequence_reference.json').read_bytes())
    if record['accession']!=accession or record['fasta_sha256']!=digest(fasta) or record['sifts_mmcif_sha256']!=digest(cif):
        raise ValueError('The deposited native sequence or SIFTS source differs from the public reference record')
    header,*lines=fasta.read_text().splitlines()
    sequence=''.join(lines)
    if not header.startswith('>sp|'+accession+'|') or not re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',sequence):
        raise ValueError('Expected a single reviewed UniProt FASTA for the frozen accession')
    if len(sequence)!=record['sequence_length'] or hashlib.sha256(sequence.encode('ascii')).hexdigest()!=record['sequence_sha256']:
        raise ValueError('Complete native sequence length or checksum differs from the public reference record')
    return sequence,cif,record

def prepare_screening(repo, out, pdb, target, exe, strategy):
    from zvss.runctx import load_context
    from zvss.stages import prepare_target
    from zvss.membrane.orientation import atom_map
    sequence,cif,source=local_references(pdb.parent,target)
    work=out/'zvss';work.mkdir();shutil.copytree(repo/'03_virtual_screening/configs',work/'configs')
    ref=work/'references';ref.mkdir(); pdb_id=target['pdb_id'].upper()
    if not re.fullmatch('[0-9A-Z]{4}',pdb_id):raise ValueError('Invalid four-character PDB accession')
    rec=ref/(pdb_id+'.pdb');shutil.copyfile(pdb,rec);shutil.copyfile(cif,ref/cif.name)
    cfg=membrane_profile(repo,work,pdb,target,pdb.parent)
    cfg.update(native_sequence=sequence,native_length=len(sequence))
    cfg['structures']={'primary':{'pdb_id':pdb_id,'chain':target['chain'],'role':'shared reviewed docking receptor'}}
    cfg['structures_dir']=str(ref);(work/'target.yaml').write_text(yaml.safe_dump(cfg))
    write_json(work/'host.json',{'defaults':{'allow_reference_network':False,'reference_structure_sha256':digest(pdb)},'paths':{'structures_dir':str(ref),'reference_structure':str(rec)},'tools':{'vina':[exe]},'executors':{'md_openmm_linux':{'mode':'disabled','note':'Fixed pose challenge ends at candidate selection'}}})
    options={}
    if strategy=='crystal_consensus_v1':
        ref_ligand=pdb.parent/'reference.sdf';options={'scoring':{'activity_priority':strategy,'crystal_reference_sdf':str(ref_ligand),'crystal_reference_sha256':digest(ref_ligand)}}
    ctx=load_context(root=str(work),run_id='screen',target_profile=str(work/'target.yaml'),budget_config=str(work/'configs/budgets/quick.yaml'),host_config=str(work/'host.json'),overrides=options)
    summary=prepare_target(ctx)
    mapping=summary.get('mapping',{})
    if (summary.get('status')!='ok' or summary['allow_reference_network'] or summary['native_sequence_length']!=len(sequence)
            or mapping.get('source')!='sifts_pdbx_sifts_xref_db' or summary.get('mapping_local_pdb_residue_check')!='passed'
            or summary['fetch'].get('sha256')!=digest(pdb) or summary['mapping_source_fetch'].get('sha256')!=digest(cif)):
        raise ValueError('Local target preparation did not verify the frozen receptor, native sequence and SIFTS mapping')
    observed={key[1] for key in atom_map(pdb.parent/'receptor.pdb') if key[0]==target['chain']}
    declared={res for low,high in target['native_residues_observed'] for res in range(low,high+1)}
    with Path(summary['mapping_paths']['csv']).open(newline='') as f:
        mapped={int(r['auth_seq_id']) for r in csv.DictReader(f) if r['chain']==target['chain'] and r['source']=='sifts' and
                r['construct_match']=='True' and r['auth_seq_id'] and r['auth_seq_id']==r['uniprot_resseq']}
    derived=atom_map(Path(ctx.ref_dir())/'receptor.pdb')
    if declared!=observed or not observed.issubset(mapped) or derived!=atom_map(pdb):
        raise ValueError('Native chain, residue identities, or prepared heavy coordinates changed during target preparation')
    write_json(out/'target_preflight.json',{'native_accession':target['accession'],'native_sequence_length':len(sequence),
               'fasta_sha256':source['fasta_sha256'],'sequence_sha256':source['sequence_sha256'],'sifts_mmcif_sha256':digest(cif),
               'prepared_receptor_sha256':digest(pdb),'mapped_observed_residues':len(observed),'coordinate_matched_heavy_atoms':len(derived),
               'mapping_source':mapping['source'],'mapping_summary':mapping,'allow_reference_network':False})
    hints={'engine':'vina','engine_version':V['version'],'receptor_file':str(rec),'receptor_sha256':digest(rec),'box':{'center':target['center'],'size':target['size']},'seed':V['seed']}
    return ctx,hints

def screening(ctx, hints, out):
    from zvss.stages import run_all
    work=out/'zvss'
    state=run_all(ctx,{'input_dirs':[str(out/'poses')],'manifest':None,'recursive':False,'hints':hints},progress=lambda stage,info:print(stage,info.get('status'),flush=True))
    if state.get('errors'):raise RuntimeError(f'ZVSS stage error: {state["errors"]}')
    base=work/'runs/screen/stages'
    ranking=json.loads((base/'scoring/summary.json').read_bytes())['ranking'];selection=json.loads((base/'selection/summary.json').read_bytes())
    mapping=collections.defaultdict(list)
    # A new, exclusive ZVSS workspace and SQLite database are created per cohort.
    for item in ctx.db.query('SELECT source_file,source_hash,rank_in_job,compound_id,scores FROM pose ORDER BY rank_in_job'):
        mapping[Path(item['source_file']).stem].append((item['compound_id'],item['source_hash'],json.loads(item['scores'])['vina_affinity_kcal_mol']))
    return ranking,selection,mapping

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('input',type=Path);ap.add_argument('out',type=Path)
    ap.add_argument('--repo',type=Path,default=Path(__file__).resolve().parents[2]);ap.add_argument('--workers',type=int,default=V['concurrent_ligands']);ap.add_argument('--strategy',choices=['stock','crystal_consensus_v1'],default='stock');args=ap.parse_args()
    if not 1<=args.workers<=V['concurrent_ligands']:raise ValueError('Invalid cohort worker allocation')
    repo=args.repo.resolve();inputs=args.input.resolve();out=args.out.resolve();cohort=ligands(inputs/'ligands.csv')
    sys.path.insert(0,str(repo/'00_workbench'))
    from yuanhe.version import identity
    git=identity()['source']['commit']
    sys.path[:0]=[str(repo/'02_docking/src'),str(repo/'03_virtual_screening/src')]
    from sbvs2.docking.box import Box
    from sbvs2.docking.vina_official import vina_version
    runtime=json.loads((repo/'deployment/runtime.json').read_bytes());exe=runtime['vina'];vina_version(exe)
    target=json.loads((inputs/'target.json').read_bytes());box=Box(tuple(target['center']),tuple(target['size']),'reference_ligand')
    if len(box.center)!=3 or len(box.size)!=3 or any(v in box.validate() for v in ['NON_FINITE','NON_POSITIVE_SIZE']):raise ValueError('Invalid shared box')
    ref,=list(Chem.SDMolSupplier(str(inputs/'reference.sdf')))
    if ref is None:raise ValueError('Invalid crystal reference ligand')
    ref_smiles=Chem.MolToSmiles(ref);out.mkdir(parents=True,exist_ok=False);(out/'poses').mkdir();start=time.monotonic()
    pdb=inputs/'prepared_receptor.pdb';pdbqt=inputs/'prepared_receptor.pdbqt'
    shared_names=['ligands.csv','target.json','reference.sdf','receptor.pdb','opm_reference.pdb',pdb.name,pdbqt.name,'receptor_preparation.json',
                  target['accession']+'.fasta',target['pdb_id'].lower()+'_updated.cif','sequence_reference.json']
    preparation=json.loads((inputs/'receptor_preparation.json').read_bytes())
    if any(digest(path)!=preparation[field] for field,path in [('observed_pdb_sha256',inputs/'receptor.pdb'),('prepared_pdb_sha256',pdb),('prepared_pdbqt_sha256',pdbqt)]):
        raise ValueError('Prepared docking receptor and observed membrane coordinates are not bound to the same frozen evidence')
    registration=json.loads((inputs.parent/'preregistration.json').read_bytes())
    if registration['source']['worker_sha256']!=digest(Path(__file__)) or registration['source']['protocol_sha256']!=digest(PROTOCOL_FILE) or registration['source']['commit']!=git or registration['strategy']!=args.strategy:
        raise ValueError('Scoring runtime differs from the frozen public study')
    write_json(out/'frozen.json',{'preregistration':registration,'protocol_sha256':digest(PROTOCOL_FILE),'runner_sha256':digest(Path(__file__)),'commit':git,'vina_binary_sha256':digest(Path(exe)),
          'rdkit':rdBase.rdkitVersion,'rows':len(cohort),'workers':args.workers,'input_sha256':{name:digest(inputs/name) for name in shared_names},'used_receptor_pdbqt_sha256':digest(pdbqt)})
    ctx,hints=prepare_screening(repo,out,pdb,target,exe,args.strategy)
    control=out/'control';(control/'poses').mkdir(parents=True)
    control_job=dock(({'blind_id':'CRYSTAL','smiles':ref_smiles},ref_smiles,exe,pdbqt,box,control))
    if control_job['status']=='docked':
        from zvss.crystal_control import assess
        try:quality={'status':'measured',**assess(inputs/'reference.sdf',control/'poses/CRYSTAL.sdf')}
        except ValueError as exc:quality={'status':'measurement_failed','reason':str(exc)}
    else:quality={'status':control_job['status'],'reason':control_job['error']}
    write_json(out/'crystal_control.json',quality)
    if quality.get('status')!='measured' or not all(math.isfinite(quality[key]) for key in ('top1_rmsd_A','best_rmsd_A')):
        raise ValueError('Native co-crystal redocking control could not be measured: '+str(quality.get('reason',quality['status'])))
    cached={};(out/'jobs').mkdir(exist_ok=True)
    for previous in sorted(out.parent.glob('attempt-*'),reverse=True):
        if previous==out:continue
        for row in cohort:
            bid=row['blind_id'];record=previous/'jobs'/bid/'result.json';sdf=previous/'poses'/(bid+'.sdf')
            if bid in cached or not record.is_file() or not sdf.is_file():continue
            old=json.loads(record.read_text());original=previous/'frozen.json'
            if not original.is_file():continue
            binding=json.loads(original.read_text());current=json.loads((out/'frozen.json').read_text())
            if any(binding.get(k)!=current[k] for k in ('protocol_sha256','runner_sha256','commit','input_sha256','vina_binary_sha256','used_receptor_pdbqt_sha256')):continue
            if old.get('status')=='docked' and old['blind_id']==bid and digest(sdf)==old['pose_sdf_sha256']:
                shutil.copyfile(sdf,out/'poses'/sdf.name);(out/'jobs'/bid).mkdir();write_json(out/'jobs'/bid/'result.json',old);cached[bid]=old
    with concurrent.futures.ProcessPoolExecutor(max_workers=min(args.workers,len(cohort))) as pool:
        fresh=pool.map(dock,((r,ref_smiles,exe,pdbqt,box,out) for r in cohort if r['blind_id'] not in cached))
        results=sorted([*cached.values(),*fresh],key=lambda r:r['blind_id'])
    ranking,selection,mapping=[],{},{};screen_error=None
    if any(r['status']=='docked' for r in results):
        try:ranking,selection,mapping=screening(ctx,hints,out)
        except Exception as exc:screen_error=f'{type(exc).__name__}: {exc}'
    ranks={e['compound_id']:(i,e) for i,e in enumerate(ranking,1)}
    roles={e['compound_id']:(role,e.get('selection_order',i)) for role in ['primary','preliminary','exploratory'] for i,e in enumerate(selection.get(role,[]),1)}
    counts=collections.Counter(cid for values in mapping.values() for cid in {v[0] for v in values});rows=[]
    for r in results:
        bid=r['blind_id'];row={k:r.get(k) for k in ['blind_id','vina_best','heavy_atoms','reference_similarity','status','pose_count','pose_sdf_sha256','elapsed_seconds','error']}
        poses=mapping.get(bid,[]);cids={v[0] for v in poses}; cid=next(iter(cids)) if len(cids)==1 else None
        identical=bool(poses) and all(v[1]==r['pose_sdf_sha256'] for v in poses) and [v[2] for v in poses]==r.get('mode_scores')
        row['shared_poses_verified']=identical
        if r['status']=='docked' and cid in ranks and counts[cid]==1 and identical:
            rank,entry=ranks[cid];verdict=selection.get('qualification',{}).get(cid,{})
            role,order=roles.get(cid,('abstain',None));row.update(status='scored',zvss_tier=entry['tier'],zvss_evidence=entry['evidence_score'],native_rank=rank,
              selection_role=role,selection_order=order,qualification=verdict.get('qualification'),formal_qualified=verdict.get('formal_qualified'),
              evidence_coverage=entry.get('evidence_coverage'),representative_vina=entry.get('raw',{}).get('affinity'),compound_id=cid,representative_pose=entry['pose_id'],activity_priority_score=entry.get('activity_priority_score'))
        elif r['status']=='docked':row.update(status='zvss_pipeline_failed' if screen_error else 'zvss_identity_or_pose_binding_unresolved',selection_role='abstain',error=screen_error or f'{len(cids)} ZVSS identities, {len(poses)} imported poses for {r["pose_count"]} modes, shared_pose_identity={identical}')
        else:row['selection_role']='abstain'
        rows.append(row)
    keys='blind_id vina_best zvss_tier zvss_evidence heavy_atoms reference_similarity selection_role selection_order status native_rank qualification formal_qualified evidence_coverage representative_vina compound_id representative_pose pose_count pose_sdf_sha256 shared_poses_verified elapsed_seconds error activity_priority_score'.split()
    with (out/'scores.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader();writer.writerows(rows)
    receipts={'seconds':round(time.monotonic()-start,3),'rows':len(rows),'statuses':dict(collections.Counter(r['status'] for r in rows)),'artifacts':{}}
    receipts.update(strategy=args.strategy,public_data_replay=registration['study'],crystal_control=quality,receptor_preparation=preparation,
        target_preflight=json.loads((out/'target_preflight.json').read_text()),frozen_inputs=json.loads((out/'frozen.json').read_text()),
        coverage={'requested':len(rows),'vina_scored':sum(r['vina_best'] is not None for r in rows),'zvss_scored':sum(r['status']=='scored' for r in rows),
                  'verified_shared_pose_parents':sum(r['shared_poses_verified'] for r in rows),'formal_primary':sum(r['selection_role']=='primary' for r in rows)})
    orientation=out/'zvss/orientation/verified_transfer.json'
    if orientation.is_file():receipts['verified_orientation']=json.loads(orientation.read_text())
    for path in [out/'scores.csv',out/'frozen.json',out/'zvss/runs/screen/stages/scoring/summary.json',out/'zvss/runs/screen/stages/selection/summary.json',out/'zvss/runs/screen/stages/membrane/summary.json']:
        if path.exists():receipts['artifacts'][str(path.relative_to(out))]=digest(path)
    write_json(out/'receipt.json',receipts);print(json.dumps(receipts),flush=True)
    if screen_error:raise RuntimeError(screen_error)

if __name__=='__main__':
    try:main()
    except Exception as exc:
        # Server launch always supplies the exclusive attempt directory as argv[2].
        if len(sys.argv)>2:
            attempt=Path(sys.argv[2]);attempt.mkdir(parents=True,exist_ok=True)
            error=str(exc).replace(str(Path(__file__).resolve().parents[2]),'[source]').replace(str(attempt.parent),'[task]')
            error=re.sub(r'/(?:home|mnt|tmp)/[^\s]+','[local file]',error)
            write_json(attempt/'worker_error.json',{'type':type(exc).__name__,'error':error[:2200]})
        raise
