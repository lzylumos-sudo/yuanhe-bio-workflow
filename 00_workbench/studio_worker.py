"""Isolated workers started only by the local UI task manager."""
from __future__ import annotations
import argparse,json,math,os,subprocess,sys,time,traceback
from pathlib import Path
from webui import workflow as w
from webui.studio import within

def receptor(d,c,p,out):
 from pdbfixer import PDBFixer
 from openmm import Platform,unit
 from openmm.app import PDBFile,Modeller,ForceField
 from scientific import artifacts as integrity
 from scientific.receptor_repair import remove_reviewed_sidechains,finish_rebuild_record,hydrogen_geometry,refine_added_atoms,initialize_missing_template
 w.require(d,'prepare');src=d/'prepare/receptor_full.pdb'
 ph=float(p.get('pH',7.4))
 if not math.isfinite(ph) or not 0<=ph<=14:raise ValueError('pH Invalid')
 audit=integrity.peptide_geometry(src);fragmentation=None
 w.atomic(out/'receptor_integrity.json',{'input':audit})
 if audit['missing_backbone_atoms']:raise ValueError('Missing receptor backbone atoms require separate structural preparation; inspect receptor_integrity.json')
 preparation_source=src
 if audit['long_peptide_connections']:
  if p.get('allow_chain_fragments') is not True:raise ValueError('Long peptide connection detected; inspect receptor_integrity.json. Explicit exploratory chain-fragment preparation is required; no loop is rebuilt.')
  preparation_source=out/'segmented_input.pdb'
  fragmentation=integrity.fragment_receptor(src,preparation_source,audit)
 elif audit['exploratory_fragment_marker']:
  raise ValueError('Previously fragmented input requires its original preparation evidence; use the original source')
 fixer=PDBFixer(filename=str(preparation_source),platform=Platform.getPlatformByName('CPU'))
 initial_topology=integrity.peptide_topology_audit(fixer.topology,fixer.positions)
 if not initial_topology['passed']:raise ValueError('Explicit receptor topology still contains a long peptide bond')
 sidechain_rebuild=remove_reviewed_sidechains(fixer,p)
 if sidechain_rebuild:w.atomic(out/'sidechain_rebuild.json',sidechain_rebuild)
 fixer.findMissingResidues();fixer.findNonstandardResidues();fixer.findMissingAtoms()
 report={'pH':ph,'input_sha256':w.digest(src),'missing_residues':str(fixer.missingResidues),'nonstandard_residues':str(fixer.nonstandardResidues),'missing_heavy_atoms':{r.id:[x.name for x in a] for r,a in fixer.missingAtoms.items()},'missing_terminal_atoms':{r.id:a for r,a in fixer.missingTerminals.items()},'mutations':'preserved','scientific_review_required':True,'connectivity_input':audit,'fragmentation':fragmentation}
 w.atomic(out/'result.json',report)
 if fixer.missingResidues or fixer.nonstandardResidues:raise ValueError('Missing or nonstandard residues require review; no automatic rebuilding or deletion')
 if fixer.missingAtoms and not p.get('repair_sidechains'):raise ValueError('Missing side-chain heavy atoms; review the report and explicitly allow completion')
 before={(a.residue.chain.id,a.residue.id,a.residue.insertionCode,a.name):v.value_in_unit(unit.nanometer) for a,v in zip(fixer.topology.atoms(),fixer.positions) if a.element and a.element.symbol!='H'}
 if len(before)!=sum(a.element is not None and a.element.symbol!='H' for a in fixer.topology.atoms()):raise ValueError('Ambiguous original heavy-atom author identifiers')
 fixer.addMissingAtoms(seed=c['seed'])
 pos=fixer.positions.value_in_unit(unit.nanometer)
 for a in fixer.topology.atoms():
  key=(a.residue.chain.id,a.residue.id,a.residue.insertionCode,a.name)
  if key in before:pos[a.index]=before[key]
 # Complete heavy atoms first and restore the approved coordinate frame before H optimization.
 fixer.positions=pos*unit.nanometer
 fixed_keys={(chain,residue,icode.strip(),name) for chain,residue,icode,name in before}
 template_initialization=initialize_missing_template(fixer,fixed_keys,p)
 w.atomic(out/'template_initialization.json',template_initialization)
 import random
 random.seed(int(c['seed']))
 forcefield=ForceField('amber14-all.xml','amber14/tip3p.xml')
 fixer.addMissingHydrogens(ph,forcefield=forcefield)
 fixed_keys={(chain,residue,icode.strip(),name) for chain,residue,icode,name in before}
 fixer.positions,refinement=refine_added_atoms(fixer.topology,fixer.positions,fixed_keys,forcefield)
 w.atomic(out/'added_atom_refinement.json',refinement)
 if not refinement['passed']:raise ValueError('Added heavy-atom bond/proximity geometry failed; inspect added_atom_refinement.json')
 pos=fixer.positions.value_in_unit(unit.nanometer)
 target=out/'receptor.pdb'
 with target.open('w') as f:
  if fragmentation:f.write(integrity.FRAGMENT_REMARK+'\n')
  PDBFile.writeFile(fixer.topology,pos*unit.nanometer,f,keepIds=True)
 reread=PDBFile(str(target))
 connectivity=integrity.peptide_geometry(target);topology=integrity.peptide_topology_audit(reread.topology,reread.positions)
 original={(a.residue.chain.id,a.residue.id,a.residue.insertionCode,a.name):v for a,v in zip(reread.topology.atoms(),reread.positions.value_in_unit(unit.nanometer)) if a.element and a.element.symbol!='H'}
 if any(key not in original or max(abs(original[key][i]-value[i]) for i in range(3))>0.00011 for key,value in before.items()):raise ValueError('Receptor heavy-atom identity or coordinates changed')
 if not connectivity['passed'] or not topology['passed']:raise ValueError('Prepared receptor has invalid peptide connectivity')
 if fragmentation:
  termini=[]
  for chain in reread.topology.chains():
   residues=list(chain.residues())
   for role,residue in [('N',residues[0]),('C',residues[-1])]:
    termini.append({'role':role,'chain':chain.id,'residue':residue.id,'insertion_code':residue.insertionCode,'atoms':[a.name for a in residue.atoms()],'nitrogen_hydrogens':[b.name for a,b in [(x,y) for x,y in reread.topology.bonds()]+[(y,x) for x,y in reread.topology.bonds()] if a.residue==residue and a.name=='N' and b.element and b.element.symbol=='H']})
  fragmentation['prepared_termini']=termini
  if reread.topology.getNumChains()!=len(audit['segments'])+len(audit['long_peptide_connections']):raise ValueError('Fragment chain separation did not survive PDB round trip')
  for gap in fragmentation['new_termini']:
   for role,key in [('C','C_terminal'),('N','N_terminal')]:
    expected=gap[key];found=next((t for t in termini if t['role']==role and t['chain']==expected['chain'] and t['residue']==expected['residue'] and t['insertion_code'].strip()==expected['insertion_code']),None)
    if found is None or (role=='C' and 'OXT' not in found['atoms']) or (role=='N' and not found['nitrogen_hydrogens']):raise ValueError('Artificial terminal chemistry was not generated')
 sidechain_rebuild=finish_rebuild_record(sidechain_rebuild,reread.topology,reread.positions)
 if sidechain_rebuild:w.atomic(out/'sidechain_rebuild.json',sidechain_rebuild)
 try:
  from sbvs2.docking.pdbqt import receptor_to_pdbqt
  import meeko,importlib.metadata
 except ImportError as error:
  raise RuntimeError('Receptor preparation requires RDKit and Meeko in the selected runtime interpreter: '+sys.executable) from error
 # Run the unchanged docking preparer before accepting this receptor.
 meeko_path=receptor_to_pdbqt(target,out/'meeko_checked_receptor')
 meeko_check={'passed':True,'runtime_python':sys.executable,'meeko_version':importlib.metadata.version('meeko'),'pdbqt':str(meeko_path.relative_to(d)),'sha256':w.digest(meeko_path)}
 hydrogen_audit=hydrogen_geometry(reread.topology,reread.positions)
 if not hydrogen_audit['passed']:raise ValueError('Prepared hydrogen bond geometry failed')
 report.update(connectivity_output=connectivity,topology_output=topology,fragmentation=fragmentation,
               sidechain_rebuild=sidechain_rebuild,template_initialization=template_initialization,hydrogen_geometry=hydrogen_audit,added_atom_refinement=refinement,meeko_check=meeko_check,
               hydrogen_forcefield=['amber14-all.xml','amber14/tip3p.xml'])
 w.atomic(out/'receptor_integrity.json',{'input':audit,'output':connectivity,'topology':topology,'fragmentation':fragmentation})
 report.update(receptor=str(target.relative_to(d)),sha256=w.digest(target),note='Construct identity and all unselected original heavy atoms preserved; explicitly selected sidechains, added atoms and artificial termini require review; no wild-type reversion')
 return report

def environment(d,c,p,out):
 from webui.readiness import collect
 result=collect(c,w.ROOT,publish=lambda value:w.atomic(out/'result.json',value))
 if not result['all_runtime_checks_pass']:raise RuntimeError('Deployment readiness blocked; inspect result.json')
 return result


def main():
 parser=argparse.ArgumentParser();parser.add_argument('--run-id',required=True);parser.add_argument('--operation',required=True);a=parser.parse_args()
 if not a.operation or any(x in a.operation for x in ('/','\\','..')):raise ValueError('Invalid operation identifier')
 d=w.run_dir(a.run_id);out=d/'operations'/a.operation;req=w.read(out/'request.json');rec=w.read(out/'operation.json')
 if rec['status']!='running':return 1
 c=req['config'];p=req['payload'];kind=req['kind']
 os.environ['PATH']=str(Path(sys.executable).parent)+os.pathsep+os.environ.get('PATH','')
 lease_context=None
 try:
  if kind in {'md_build','md_run','md_extend'}:
   from research.resources import md_gpu_session,disk_guard
   resource=c.get('research') or {'md_concurrency':1,'md_gpu_min_free_mib':0}
   if c.get('research'):disk_guard(d,resource)
   lease_context=md_gpu_session(d,resource,out/'gpu_admission.json');lease_context.__enter__()
   p={**p,'gpu_id':'0'}
  if kind=='receptor':result=receptor(d,c,p,out)
  elif kind=='md_extend':
   from scientific.research_extension import run
   result=run(d,c,p,out)
  elif kind=='environment':result=environment(d,c,p,out)
  elif kind=='md_validation':
   from scientific.validation import run
   result=run(d,c,p,out,w.ROOT)
  elif kind=='install_membrane':
   subprocess.run(['bash',str(w.ROOT/'deployment/install_membrane.sh')],check=True,timeout=7200)
   result={'status':'installed','md_python':'/opt/yuanhe/envs/membrane/bin/python','scientific_validation':'not_run'}
  else:
   from scientific import membrane
   result={'md_build':membrane.build,'md_run':membrane.run,'md_analyze':membrane.analyze}[kind](d,c,p,out)
  w.atomic(out/'result.json',result)
  if w.read(out/'operation.json')['status']=='running':w.atomic(out/'operation.json',{**rec,'status':'completed','ended':time.time()})
  return 0
 except Exception as e:
  traceback.print_exc()
  if kind=='md_build':
   ident=w.read(out/'result.json',{}).get('system_id')
   if ident:
    folder=d/'md_systems'/ident;meta=w.read(folder/'system.json',{})
    from scientific.ligand_identity import CandidateRejected
    w.atomic(folder/'system.json',{**meta,'status':'skipped' if isinstance(e,CandidateRejected) else 'failed','error':str(e)})
  if w.read(out/'operation.json')['status']=='running':w.atomic(out/'operation.json',{**rec,'status':'failed','error':str(e),'ended':time.time()})
  return 1
 finally:
  if lease_context:lease_context.__exit__(None,None,None)
if __name__=='__main__':raise SystemExit(main())
