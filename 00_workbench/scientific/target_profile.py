"""Bind research screening to local structure and residue-numbering evidence."""
import json
from pathlib import Path
import shutil
from .artifacts import atomic, digest


def bind_ecmurj(workspace):
    import yaml
    profile = workspace/'configs/targets/ecmurj.yaml'
    data = yaml.safe_load(profile.read_text())
    folder = workspace/'configs/references/ecmurj'
    manifest = folder/'sources.json'
    if not manifest.is_file():
        raise ValueError('Missing packaged EcMurJ references. Restore 03_virtual_screening/configs/references/ecmurj from the installed release.')
    sources = json.loads(manifest.read_text())
    primary = data['structures']['primary']
    expected = dict(target_id=data['target_id'], pdb_id=primary['pdb_id'], chain=primary['chain'],
                    uniprot=data['uniprot'], native_length=data['native_length'])
    if any(sources.get(key) != value for key,value in expected.items()):
        raise ValueError('Packaged reference identity differs from the EcMurJ target profile')
    for role in ('structure','sequence'):
        entry = sources[role]
        name = entry['file']
        if Path(name).name != name or not (folder/name).is_file() or digest(folder/name) != entry['sha256']:
            raise ValueError(f'Invalid packaged EcMurJ {role}. Restore 03_virtual_screening/configs/references/ecmurj/{name} from the installed release.')
    fasta = (folder/sources['sequence']['file']).read_text().splitlines()
    sequence = ''.join(line.strip() for line in fasta[1:])
    if not fasta or not fasta[0].startswith('>sp|'+data['uniprot']+'|') or len(sequence) != data['native_length'] or not sequence.isalpha():
        raise ValueError('Packaged FASTA accession or sequence differs from the EcMurJ profile')
    with (folder/sources['structure']['file']).open() as cif:
        if cif.readline().strip().lower() != 'data_'+primary['pdb_id'].lower():
            raise ValueError('Packaged mmCIF accession differs from the EcMurJ profile')
    data['native_sequence'] = sequence
    profile.write_text(yaml.safe_dump(data,sort_keys=False))
    atomic(workspace/'reference_sources.json',{'allow_reference_network':False,**sources})
    return folder/sources['structure']['file']

def bind_generic(workspace,run_dir,config):
 import yaml
 source=Path(run_dir)/'input.pdb'
 if not source.is_file():raise ValueError('Uploaded input snapshot is missing')
 folder=Path(workspace)/'input_structure';folder.mkdir()
 shutil.copy2(source,folder/'USER_INPUT.pdb')
 profile=Path(workspace)/'configs/targets/generic.yaml'
 data=yaml.safe_load(profile.read_text())
 data['structures']={'primary':{'pdb_id':'USER_INPUT','chain':config['receptor_chain'],'role':'Exact uploaded input; no external accession inferred'}}
 data['construct']={'native_range':config['receptor_range'],'label_native_offset':0,'note':'Identity map in uploaded author numbering; not a UniProt mapping'}
 data['structures_dir']=str(folder)
 data['native_length']=0;data['native_sequence']='';data['uniprot']=''
 profile.write_text(yaml.safe_dump(data,sort_keys=False))
 return folder
