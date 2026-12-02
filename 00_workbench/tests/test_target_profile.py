import json
import shutil
import sys
from pathlib import Path
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from scientific.target_profile import bind_ecmurj,bind_generic

SCREEN=Path(__file__).resolve().parents[2]/'03_virtual_screening'

def test_generic_profile_uses_uploaded_chain_and_file(tmp_path):
 yaml=pytest.importorskip('yaml')
 d=tmp_path/'run';d.mkdir();(d/'input.pdb').write_text('original uploaded data')
 w=tmp_path/'workspace';p=w/'configs/targets/generic.yaml';p.parent.mkdir(parents=True);p.write_text('target_id: generic\nstructures: {primary: {pdb_id: 1DRF, chain: A}}\n')
 folder=bind_generic(w,d,{'receptor_chain':'C','receptor_range':[5,200]})
 data=yaml.safe_load(p.read_text())
 assert data['structures']['primary']['pdb_id']=='USER_INPUT'
 assert data['structures']['primary']['chain']=='C'
 assert (folder/'USER_INPUT.pdb').read_text()=='original uploaded data'
 assert data['uniprot']==''


def test_native_reference_mapping_is_complete_without_network(tmp_path,monkeypatch):
 monkeypatch.syspath_prepend(str(SCREEN/'src'))
 from zvss.receptor import sifts
 from zvss.runctx import load_context
 from zvss.stages import prepare_target
 monkeypatch.setattr(sifts,'fetch',lambda *args,**kwargs:pytest.fail('Offline target requested external data'))
 shutil.copytree(SCREEN/'configs',tmp_path/'configs')
 cif=bind_ecmurj(tmp_path)
 sources=json.loads((tmp_path/'reference_sources.json').read_text())
 host=tmp_path/'host.json';host.write_text(json.dumps({
     'paths':{'structures_dir':str(cif.parent),'reference_structure':str(cif)},
     'defaults':{'allow_reference_network':False,'reference_structure_sha256':sources['structure']['sha256']}}))
 # A coincidentally matching PDB must never override the bound SIFTS mmCIF.
 (cif.parent/'9nu4.pdb').write_text('unrelated')
 ctx=load_context(root=str(tmp_path),target_profile=str(tmp_path/'configs/targets/ecmurj.yaml'),
                  host_config=str(host),run_id='local-proof')
 result=prepare_target(ctx)
 assert result['status']=='ok' and result['allow_reference_network'] is False
 assert result['fetch']['sha256']==sources['structure']['sha256'] and result['fetch']['path']==str(cif)
 assert result['native_sequence_length']==511 and result['mapping']['mapped_residues']==498
 assert result['mapping']['native_range']==[3,500] and result['mapping']['source']=='sifts_pdbx_sifts_xref_db'
 mapping=json.loads(Path(result['mapping_paths']['json']).read_text())
 assert {row['auth_seq_id'] for row in mapping['mismatches']}=={5,12,13}
 cif.write_text('corrupted after review')
 with pytest.raises(ValueError,match='SHA256'):prepare_target(ctx)


@pytest.mark.parametrize('name',['P0AF16.fasta','9nu4_updated.cif'])
@pytest.mark.parametrize('damage',['missing','changed'])
def test_wrong_bundle_cannot_fall_back_to_network(tmp_path,name,damage):
 shutil.copytree(SCREEN/'configs',tmp_path/'configs')
 file=tmp_path/'configs/references/ecmurj'/name
 if damage=='missing':file.unlink()
 else:file.write_text('wrong accession')
 with pytest.raises(ValueError,match=name):bind_ecmurj(tmp_path)
