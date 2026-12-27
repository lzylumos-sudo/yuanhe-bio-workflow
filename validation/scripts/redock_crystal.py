import sys, subprocess, math
from pathlib import Path
sys.path.insert(0,'/home/star/yuanhe_validate/yuanhe-bio-course/02_docking/src')
from rdkit import Chem
from rdkit.Chem import rdMolAlign
from sbvs2.docking.pdbqt import receptor_to_pdbqt, ligand_to_pdbqt
from sbvs2.docking.vina_official import export_sdf
from sbvs2.docking.run_vina import parse_vina_pdbqt
from sbvs2.docking.box import box_from_reference
target=sys.argv[1]
bench=Path('/home/star/yuanhe_validate/dekois_meta')/target; work=Path('/home/star/yuanhe_validate/crystal_redock')/target; work.mkdir(parents=True,exist_ok=True)
ref=list(Chem.SDMolSupplier(str(bench/'ligand.sdf'),removeHs=False))[0]
box=box_from_reference([tuple(p) for p in ref.GetConformer().GetPositions()],pad=5.0)
size=[max(14.0,float(s)) for s in box.size]
rec=receptor_to_pdbqt(sorted(p for p in bench.glob('*.pdb') if not p.name.startswith('._'))[0], work/'rec')
mh=Chem.AddHs(ref,addCoords=True); text,mapping=ligand_to_pdbqt(mh,0); (work/'lig.pdbqt').write_text(text)
argv=['/home/star/yuanhe_validate/vina','--receptor',str(rec),'--ligand',str(work/'lig.pdbqt'),
 '--center_x',str(box.center[0]),'--center_y',str(box.center[1]),'--center_z',str(box.center[2]),
 '--size_x',str(size[0]),'--size_y',str(size[1]),'--size_z',str(size[2]),
 '--exhaustiveness','8','--num_modes','9','--energy_range','3.0','--seed','17','--cpu','1','--out',str(work/'poses.pdbqt')]
r=subprocess.run(argv,capture_output=True,text=True); print('rc',r.returncode)
rows=parse_vina_pdbqt((work/'poses.pdbqt').read_text()); export_sdf(work/'poses.pdbqt',mh,work/'poses.sdf',rows)
poses=list(Chem.SDMolSupplier(str(work/'poses.sdf'),removeHs=False))
ref2=Chem.RemoveHs(ref)
rms=[]
for p in poses:
    try: rms.append(round(rdMolAlign.GetBestRMS(Chem.RemoveHs(p), Chem.Mol(ref2)),3))
    except Exception as e: rms.append(str(e))
print('top',rows[0]['vina_affinity'],'rmsds',rms)
import json
json.dump({'target':target,'top_affinity':rows[0]['vina_affinity'],'top1_rmsd':rms[0],'best_rmsd':min(x for x in rms if isinstance(x,float)),'rmsds':rms}, open(work/'result.json','w'), indent=1)
