"""Connectivity regressions; optional subprocess checks use real OpenMM, never MD."""
import json,os,subprocess,sys
from pathlib import Path
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from scientific import artifacts as a,membrane


def receptor(path,*,ter=False,conect=False,near=False):
    rows=[]
    for r,(rid,start) in enumerate(((215,0),(377,3.1 if near else 12))):
        if r and ter:rows.append('TER\n')
        for i,(name,dx,y) in enumerate((('N',0,0),('CA',1.45,0),('C',2,1.4),('O',1.5,2.4))):
            serial=r*4+i+1
            rows.append(f'ATOM  {serial:5d} {name:^4s} GLY A{rid:4d}    {start+dx:8.3f}{y:8.3f}{0:8.3f}{1:6.2f}{20:6.2f}          {name[0]:>2s}  \n')
    rows+=['TER\n']
    if conect:rows+=['CONECT    3    5\n']
    path.write_text(''.join(rows)+'END\n');return path


def test_long_connection_is_reported_without_seqres_and_default_build_blocks(tmp_path):
    source=receptor(tmp_path/'source.pdb');report=a.peptide_geometry(source)
    assert not report['seqres_present'] and not report['passed']
    gap=report['long_peptide_connections'][0]
    assert gap['left']['residue']=='215' and gap['right']['residue']=='377'
    with pytest.raises(ValueError,match='connectivity failed before parameterization'):
        membrane.build_prepared(tmp_path,{}, {},tmp_path,{},tmp_path/'absent.sdf',source)
    assert a.read(tmp_path/'receptor_integrity.json')['long_peptide_connections']


def test_author_number_gap_alone_does_not_split_a_reasonable_peptide(tmp_path):
    report=a.peptide_geometry(receptor(tmp_path/'near.pdb',near=True))
    assert report['passed'] and report['numbering_discontinuities']
    assert not report['long_peptide_connections']


def test_explicit_fragment_input_preserves_author_atoms_and_removes_only_bad_conect(tmp_path):
    source=receptor(tmp_path/'source.pdb',conect=True);target=tmp_path/'split.pdb'
    report=a.peptide_geometry(source);proof=a.fragment_receptor(source,target,report)
    assert [x for x in source.read_text().splitlines() if x.startswith('ATOM')]==[x for x in target.read_text().splitlines() if x.startswith('ATOM')]
    assert 'CONECT    3    5' not in target.read_text()
    assert proof['removed_explicit_cn_connections']==[[3,5]]
    assert proof['loops_rebuilt'] is False
    assert a.peptide_geometry(target)['passed']
    assert len(a.peptide_geometry(target)['segments'])==2
    assert a.peptide_geometry(target)['exploratory_fragment_marker']
    with pytest.raises(ValueError,match='explicit exploratory acknowledgement'):
        membrane.build_prepared(tmp_path,{}, {},tmp_path,{},tmp_path/'absent.sdf',target)


@pytest.mark.parametrize('explicit_conect',[False,True])
def test_real_openmm_roundtrip_and_cross_ter_conect_guard(tmp_path,explicit_conect):
    python=os.environ.get('YUANHE_TOPOLOGY_TEST_PYTHON')
    if not python:pytest.skip('Set YUANHE_TOPOLOGY_TEST_PYTHON to an existing OpenMM environment')
    source=receptor(tmp_path/'source.pdb',ter=explicit_conect,conect=explicit_conect)
    if not explicit_conect:
        target=tmp_path/'split.pdb';a.fragment_receptor(source,target,a.peptide_geometry(source));source=target
    code='''
import json,sys
from pathlib import Path
from openmm.app import PDBFile
from scientific import artifacts as a,membrane
p=Path(sys.argv[1]);pdb=PDBFile(str(p));report=a.peptide_topology_audit(pdb.topology,pdb.positions)
if sys.argv[2]=='True':
 assert a.peptide_geometry(p)['passed'] and not report['passed']
 try:membrane.build_prepared(p.parent,{}, {},p.parent,{},p.parent/'absent.sdf',p)
 except ValueError as error:assert 'before parameterization' in str(error)
 else:raise AssertionError('Explicit cross-TER long bond must block before RESP')
else:
 assert report['passed'] and report['chains']==2
 assert [(r.chain.id,r.id) for r in pdb.topology.residues()]==[('A','215'),('A','377')]
 assert not any(x.residue!=y.residue and {x.name,y.name}=={'C','N'} for x,y in pdb.topology.bonds())
print(json.dumps(report))
'''
    result=subprocess.run([python,'-B','-c',code,str(source),str(explicit_conect)],env={**os.environ,'CUDA_VISIBLE_DEVICES':'','PYTHONPATH':str(Path(__file__).resolve().parents[1])},capture_output=True,text=True,timeout=30)
    assert result.returncode==0,result.stdout+result.stderr


def test_shared_helper_is_present_in_independent_md_export(tmp_path):
    import zipfile
    root=Path(__file__).resolve().parents[2];bundle=tmp_path/'md.zip'
    result=subprocess.run([sys.executable,str(root/'deployment/package_md.py'),'--output',str(bundle)],capture_output=True,text=True,timeout=30)
    assert result.returncode==0,result.stdout+result.stderr
    with zipfile.ZipFile(bundle) as archive:
        code=archive.read('scientific/artifacts.py').decode()
        assert 'def peptide_geometry' in code and 'def peptide_topology_audit' in code
        manifest=json.loads(archive.read('MANIFEST.json'))
        import hashlib
        assert manifest['files']['scientific/artifacts.py']==hashlib.sha256(archive.read('scientific/artifacts.py')).hexdigest()
