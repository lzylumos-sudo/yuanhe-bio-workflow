"""Small artifact primitives shared by standalone scientific modules and the UI."""
import hashlib,json,os,uuid
from pathlib import Path

def read(path,default=None):
 p=Path(path)
 return json.loads(p.read_text()) if p.is_file() else default

def atomic(path,value):
 p=Path(path);p.parent.mkdir(parents=True,exist_ok=True)
 t=p.with_name(p.name+'.'+uuid.uuid4().hex+'.tmp')
 t.write_text(json.dumps(value,indent=2,ensure_ascii=False,allow_nan=False));t.replace(p)

def digest(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as f:
  for chunk in iter(lambda:f.read(1<<20),b''):h.update(chunk)
 return h.hexdigest()

def within(root,rel):
 p=(Path(root)/rel).resolve()
 if not p.is_relative_to(Path(root).resolve()) or not p.is_file():raise ValueError('Missing artifact or path escapes bundle')
 return p

def lease_fds():
 # Preserve all resource and output locks through nested engine processes.
 values=os.environ.get('YUANHE_COMPUTE_FDS',os.environ.get('YUANHE_COMPUTE_FD',''))
 fds=[]
 for value in values.split(','):
  try:
   fd=int(value);os.fstat(fd)
   if fd not in fds:fds.append(fd)
  except (ValueError,OSError):continue
 return tuple(fds)


FRAGMENT_REMARK='REMARK 950 YUANHE DISCONNECTED_RECEPTOR EXPLORATORY_ONLY'

def peptide_geometry(path,limit_A=2.0):
 """Audit author-numbered backbone adjacency without assuming SEQRES is present."""
 import math
 residues=[];segment=0;previous=None
 lines=Path(path).read_text().splitlines()
 for index,line in enumerate(lines):
  if line.startswith('TER'):
   segment+=1;previous=None;continue
  if not line.startswith('ATOM  '):continue
  key=(line[21:22],line[22:26].strip(),line[26:27],line[17:20].strip())
  if previous is not None and key[0]!=previous[0]:segment+=1
  if not residues or previous!=key:
   residues.append({'chain':key[0],'residue':key[1],'insertion_code':key[2].strip(),
    'resname':key[3],'segment':segment,'first_line':index,'atoms':{}})
  previous=key
  name=line[12:16].strip()
  point=[float(line[a:b]) for a,b in ((30,38),(38,46),(46,54))]
  if not all(math.isfinite(x) for x in point):raise ValueError('Nonfinite receptor coordinates')
  residues[-1]['atoms'].setdefault(name,{'xyz':point,'serial':int(line[6:11])})
 def label(r):return {k:r[k] for k in ('chain','residue','insertion_code','resname','segment')}
 gaps=[];numbering=[];missing=[]
 for r in residues:
  absent=[name for name in ('N','CA','C','O') if name not in r['atoms']]
  if absent:missing.append({'residue':label(r),'atoms':absent})
 for left,right in zip(residues,residues[1:]):
  if left['segment']!=right['segment']:continue
  try:
   if int(right['residue'])-int(left['residue'])>1:
    numbering.append({'left':label(left),'right':label(right),'interpretation':'Author-number discontinuity; not proof of a missing sequence or a bond break'})
  except ValueError:pass
  if 'C' not in left['atoms'] or 'N' not in right['atoms']:continue
  carbon=left['atoms']['C'];nitrogen=right['atoms']['N']
  length=math.dist(carbon['xyz'],nitrogen['xyz'])
  if length>limit_A:gaps.append({'left':label(left),'right':label(right),'distance_A':length,
   'carbon_serial':carbon['serial'],'nitrogen_serial':nitrogen['serial'],'split_before_line':right['first_line']})
 groups={}
 for r in residues:groups.setdefault(r['segment'],[]).append(r)
 return {'schema':'yuanhe.receptor-connectivity/1','source_sha256':digest(path),'max_peptide_cn_A':limit_A,
  'residues':len(residues),'segments':[{'segment':key,'residue_count':len(rs),'first':label(rs[0]),'last':label(rs[-1])} for key,rs in groups.items()],
  'long_peptide_connections':gaps,'missing_backbone_atoms':missing,'numbering_discontinuities':numbering,
  'seqres_present':any(line.startswith('SEQRES') for line in lines),
  'exploratory_fragment_marker':FRAGMENT_REMARK in lines,
  'passed':bool(residues) and not gaps and not missing,
  'scope':'Geometry/connectivity audit; numbering gaps do not determine missing sequence. No loop rebuilding or native-connectivity claim.'}


def fragment_receptor(source,target,audit):
 """Split only explicitly reviewed long C-N adjacencies; preserve ATOM records."""
 if audit['missing_backbone_atoms']:raise ValueError('Missing backbone atoms require separate structural preparation')
 if not audit['long_peptide_connections']:raise ValueError('No long peptide connection to split')
 if digest(source)!=audit['source_sha256']:raise ValueError('Receptor changed after connectivity audit')
 breaks={g['split_before_line'] for g in audit['long_peptide_connections']}
 pairs={frozenset((g['carbon_serial'],g['nitrogen_serial'])) for g in audit['long_peptide_connections']}
 result=[FRAGMENT_REMARK];removed=[]
 for index,line in enumerate(Path(source).read_text().splitlines()):
  if index in breaks:result.append('TER')
  if line.startswith('CONECT'):
   serials=[int(line[i:i+5]) for i in range(6,len(line),5) if line[i:i+5].strip()]
   if serials:
    kept=[other for other in serials[1:] if frozenset((serials[0],other)) not in pairs]
    removed.extend([[serials[0],other] for other in serials[1:] if other not in kept])
    if not kept:continue
    line='CONECT'+''.join(f'{serial:5d}' for serial in [serials[0],*kept])
  result.append(line)
 Path(target).write_text('\n'.join(result)+'\n')
 return {'explicitly_allowed':True,'scope':'exploratory_artificial_chain_termini','loops_rebuilt':False,
  'original_author_identifiers_preserved':True,'original_heavy_atom_records_preserved':True,
  'breaks':audit['long_peptide_connections'],'new_termini':[{'C_terminal':g['left'],'N_terminal':g['right']} for g in audit['long_peptide_connections']],
  'removed_explicit_cn_connections':removed,'input_sha256':audit['source_sha256'],'segmented_input_sha256':digest(target)}


def peptide_topology_audit(topology,positions,limit_A=2.0):
 """Check actual OpenMM bonds; lazy import keeps UI and standalone exports light."""
 import math
 from openmm import unit
 xyz=positions.value_in_unit(unit.angstrom);long=[]
 for left,right in topology.bonds():
  if left.residue==right.residue or {left.name,right.name}!={'C','N'}:continue
  distance=math.dist(xyz[left.index],xyz[right.index])
  if not math.isfinite(distance) or distance>limit_A:
   atom=lambda a:{'chain':a.residue.chain.id,'residue':a.residue.id,'insertion_code':a.residue.insertionCode,'atom':a.name}
   long.append({'left':atom(left),'right':atom(right),'distance_A':distance})
 return {'passed':not long,'long_peptide_bonds':long,'chains':topology.getNumChains(),'bonds':topology.getNumBonds(),'max_peptide_cn_A':limit_A}
