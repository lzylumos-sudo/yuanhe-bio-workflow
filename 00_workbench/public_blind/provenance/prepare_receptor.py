"""One-time public receptor package preparation. No candidate molecules or assay outcomes."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from openmm import Platform
from openmm.app import PDBFile
from pdbfixer import PDBFixer

here=Path(__file__).resolve()
arg=argparse.ArgumentParser();arg.add_argument('out',type=Path);arg.add_argument('--repo',required=True,type=Path);args=arg.parse_args();repo=args.repo.resolve()
sys.path[:0]=[str(repo/'00_workbench'),str(repo/'02_docking/src'),str(repo/'03_virtual_screening/src')]
from scientific import artifacts
from sbvs2.docking.pdbqt import receptor_to_pdbqt
from zvss.membrane.orientation import atom_map

out=args.out.resolve();out.mkdir(parents=True,exist_ok=False)
src=repo/'00_workbench/public_blind/scoring/DEV/receptor.pdb';audit=artifacts.peptide_geometry(src)
assert not audit['missing_backbone_atoms'];split=src
if audit['long_peptide_connections']:
    split=out/'segmented.pdb';artifacts.fragment_receptor(src,split,audit)
fix=PDBFixer(filename=str(split),platform=Platform.getPlatformByName('CPU'))
assert artifacts.peptide_topology_audit(fix.topology,fix.positions)['passed']
fix.findMissingResidues();omitted={str(k):v for k,v in fix.missingResidues.items()};fix.missingResidues={}
fix.findNonstandardResidues();assert not fix.nonstandardResidues;fix.findMissingAtoms()
missing={f'{r.chain.id}:{r.name}{r.id}':[a.name for a in atoms] for r,atoms in fix.missingAtoms.items()}
term={f'{r.chain.id}:{r.name}{r.id}':names for r,names in fix.missingTerminals.items()}
fix.addMissingAtoms(seed=17)
prepared=out/'prepared_receptor.pdb'
with prepared.open('w') as f:PDBFile.writeFile(fix.topology,fix.positions,f,keepIds=True)
lines=prepared.read_text().splitlines()
if lines and lines[0].startswith('REMARK   1 CREATED WITH OPENMM'):
    lines[0]='REMARK   1 PUBLIC 4EIY RECEPTOR PREPARATION WITH OPENMM'
    prepared.write_text('\n'.join(lines)+'\n')
before=atom_map(src);after=atom_map(prepared);assert before.keys()<=after.keys()
displacement=max(float(np.linalg.norm(np.array(before[k])-after[k])) for k in before);assert displacement<0.002
qt=receptor_to_pdbqt(prepared,out/'prepared_receptor')
atomkey=lambda line:(line[21:27],line[17:20].strip(),line[12:16].strip())
coords={atomkey(line):line[30:54] for line in prepared.read_text().splitlines() if line.startswith('ATOM  ') and line[76:78].strip()!='H'}
qt_text=qt.read_text().splitlines();fixed=[];seen=set()
for i,line in enumerate(qt_text):
    if not line.startswith(('ATOM  ','HETATM')) or line.split()[-1] in {'HD','H','HS'}:continue
    key=atomkey(line);wanted=coords[key];assert key not in seen;seen.add(key)
    if line[30:54]!=wanted:
        xyz=lambda text:np.array([float(text[i:i+8]) for i in (0,8,16)])
        shift=float(np.linalg.norm(xyz(line[30:54])-xyz(wanted)))
        if shift>0:fixed.append({'atom':list(key),'shift_A':shift})
        qt_text[i]=line[:30]+wanted+line[54:]
assert seen==set(coords);qt.write_text('\n'.join(qt_text)+'\n')
assert all(line[30:54]==coords[atomkey(line)] for line in qt.read_text().splitlines() if line.startswith(('ATOM  ','HETATM')) and line.split()[-1] not in {'HD','H','HS'})
data={'method':'PDBFixer missing side-chain and terminal heavy atoms only; Meeko default rigid receptor conversion',
      'seed':17,'loops_rebuilt':False,'peptide_breaks':audit['long_peptide_connections'],'omitted_missing_residues':omitted,
      'missing_sidechain_atoms':missing,'missing_terminal_atoms':term,'observed_heavy_atoms':len(before),'added_heavy_atoms':len(after)-len(before),
      'max_observed_heavy_atom_shift_A':displacement,'observed_pdb_sha256':artifacts.digest(src),'prepared_pdb_sha256':artifacts.digest(prepared),
      'prepared_pdbqt_sha256':artifacts.digest(qt),'script_sha256':artifacts.digest(here),'meeko_heavy_coordinates_restored':fixed,
      'verified_identical_heavy_atom_coordinates':len(seen)}
(out/'receptor_preparation.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps({k:data[k] for k in ['observed_heavy_atoms','added_heavy_atoms','max_observed_heavy_atom_shift_A','prepared_pdbqt_sha256']}))
