"""Reference networking is opt-in for the workbench and compatible with standalone use."""
import json
from pathlib import Path
import shutil

import gemmi
import pytest

from zvss.receptor import sifts
from zvss.runctx import load_context
from zvss.stages import prepare_target


MODULE=Path(__file__).resolve().parents[1]


def context(tmp, defaults):
    structures=tmp/'structures';structures.mkdir()
    host=tmp/'host.json'
    host.write_text(json.dumps({'paths':{'structures_dir':str(structures)},'defaults':defaults}))
    return load_context(root=str(tmp),host_config=str(host),target_profile=str(MODULE/'configs/targets/ecmurj.yaml'),
                        budget_config=str(MODULE/'configs/budgets/quick.yaml'))


def test_local_only_missing_inputs_and_existing_caches(tmp_path,monkeypatch):
    ctx=context(tmp_path,{'allow_reference_network':False})
    monkeypatch.setattr(sifts,'fetch',lambda *a,**k:pytest.fail('Unexpected external reference access'))
    with pytest.raises(ValueError,match='Supply 9NU4 coordinates'):prepare_target(ctx)
    packaged=MODULE/'configs/references/ecmurj'
    reference=gemmi.read_structure(str(packaged/'9nu4_updated.cif'))
    reference.write_pdb(str(tmp_path/'structures/9nu4.pdb'))
    with pytest.raises(ValueError,match='P0AF16.fasta'):prepare_target(ctx)
    cache=tmp_path/'runtime/reference_cache'
    shutil.copy2(packaged/'P0AF16.fasta',cache)
    with pytest.raises(ValueError,match='matching mmCIF'):prepare_target(ctx)
    shutil.copy2(packaged/'9nu4_updated.cif',cache)
    result=prepare_target(ctx)
    assert result['status']=='ok' and result['uniprot_fetch']['status']=='cached'
    assert result['mapping_source_fetch']['kind']=='local_mmcif'
    assert result['mapping']['mapped_residues']==498


def test_unconfigured_standalone_host_retains_fetch_behavior(tmp_path,monkeypatch):
    ctx=context(tmp_path,{})
    accessions=[]
    def fetch(pdb_id,cache_dir):
        accessions.append(pdb_id)
        return {'status':'failed'}
    monkeypatch.setattr(sifts,'fetch_structure',fetch)
    assert prepare_target(ctx)['status']=='blocked_missing_input'
    assert accessions==['9NU4']
