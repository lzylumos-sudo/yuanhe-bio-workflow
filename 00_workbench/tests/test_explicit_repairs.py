"""Regression of explicit edits and shared locks; no model or MD execution."""
import os,sys,subprocess,tempfile
from pathlib import Path
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research.resources import gpu_lease

def test_lock_namespace_is_independent_of_attempt_tmpdir(tmp_path,monkeypatch):
    monkeypatch.setenv('YUANHE_GPU_LOCK_DIR',str(tmp_path))
    gpu={'uuid':'test-shared'}
    with gpu_lease(gpu):
        monkeypatch.setenv('TMPDIR',str(tmp_path/'different-attempt'))
        monkeypatch.setattr(tempfile,'tempdir',str(tmp_path/'another-attempt'))
        with pytest.raises(BlockingIOError):
            with gpu_lease(gpu):pass
    with gpu_lease(gpu):pass

@pytest.mark.parametrize('kind',['relative','symlink','unsafe'])
def test_unsafe_lock_directory_rejected(tmp_path,monkeypatch,kind):
    root=tmp_path/'locks'
    if kind=='relative':value='relative'
    elif kind=='symlink':root.symlink_to(tmp_path,target_is_directory=True);value=str(root)
    else:root.mkdir();root.chmod(0o777);value=str(root)
    monkeypatch.setenv('YUANHE_GPU_LOCK_DIR',value)
    with pytest.raises(ValueError):
        with gpu_lease({'uuid':'test'}):pass

def test_symlink_lock_is_never_followed(tmp_path,monkeypatch):
    target=tmp_path/'target';target.write_text('unchanged')
    (tmp_path/'yuanhe-gpu-test.lock').symlink_to(target)
    monkeypatch.setenv('YUANHE_GPU_LOCK_DIR',str(tmp_path))
    with pytest.raises(OSError):
        with gpu_lease({'uuid':'test'}):pass
    assert target.read_text()=='unchanged'

def test_selected_sidechain_preserves_other_heavy_atoms_and_requires_identity(tmp_path):
    python=os.environ.get('YUANHE_TOPOLOGY_TEST_PYTHON')
    if not python:pytest.skip('Existing OpenMM interpreter required')
    script=r'''
from types import SimpleNamespace
from openmm import unit,Vec3
from openmm.app import Topology,element
from scientific.receptor_repair import remove_reviewed_sidechains,atom_key,hydrogen_geometry
top=Topology();ch=top.addChain('A');r=top.addResidue('ILE',ch,'165')
for name,el in [('N',element.nitrogen),('CA',element.carbon),('C',element.carbon),('O',element.oxygen),('CB',element.carbon),('CG1',element.carbon),('CG2',element.carbon),('CD1',element.carbon)]:
 top.addAtom(name,el,r)
r2=top.addResidue('GLY',ch,'166');top.addAtom('CA',element.carbon,r2)
pos=[Vec3(i,0,0) for i in range(9)]*unit.angstrom
fix=SimpleNamespace(topology=top,positions=pos)
for bad in ({'sidechain_residues':['A:165']},{'sidechain_residues':['A:999'],'allow_sidechain_rebuild':True,'sidechain_reason':'fixture'}):
 try:remove_reviewed_sidechains(fix,bad)
 except ValueError:pass
 else:raise AssertionError('Explicit review and real identity required')
before={atom_key(a):list(pos[a.index].value_in_unit(unit.angstrom)) for a in top.atoms()}
args={'sidechain_residues':['A:165'],'allow_sidechain_rebuild':True,'sidechain_reason':'fixture'}
top.addBond(list(top.atoms())[4],list(top.atoms())[8])
try:remove_reviewed_sidechains(fix,args)
except ValueError as e:assert 'cross-residue' in str(e)
else:raise AssertionError('Sidechain covalent connections must reject')
top._bonds.pop()
record=remove_reviewed_sidechains(fix,args)
after={atom_key(a):list(fix.positions[a.index].value_in_unit(unit.angstrom)) for a in fix.topology.atoms()}
assert set(before)-set(after)=={('A','165','',x) for x in ('CB','CG1','CG2','CD1')}
assert all(max(abs(x-y) for x,y in zip(before[k],v))<1e-12 for k,v in after.items())
assert len(record['removed_heavy_atoms'])==4
dup=fix.topology.addChain('A');fix.topology.addResidue('ILE',dup,'165')
try:remove_reviewed_sidechains(fix,{'sidechain_residues':['A:165'],'allow_sidechain_rebuild':True,'sidechain_reason':'fixture'})
except ValueError as e:assert 'ambiguous' in str(e)
else:raise AssertionError('Duplicate author identities must reject')
top2=Topology();r=top2.addResidue('GLY',top2.addChain('A'),'1')
n=top2.addAtom('N',element.nitrogen,r);h=top2.addAtom('H',element.hydrogen,r);top2.addBond(n,h)
assert hydrogen_geometry(top2,[Vec3(0,0,0),Vec3(1.01,0,0)]*unit.angstrom)['passed']
assert not hydrogen_geometry(top2,[Vec3(0,0,0),Vec3(1.8,0,0)]*unit.angstrom)['passed']
from openmm.app import ForceField
from scientific.receptor_repair import refine_added_atoms
water=Topology();wr=water.addResidue('HOH',water.addChain('W'),'1')
o=water.addAtom('O',element.oxygen,wr);h1=water.addAtom('H1',element.hydrogen,wr);h2=water.addAtom('H2',element.hydrogen,wr)
water.addBond(o,h1);water.addBond(o,h2)
initial=[Vec3(1,2,3),Vec3(2.2,2,3),Vec3(.8,3.2,3)]*unit.angstrom
result,audit=refine_added_atoms(water,initial,{atom_key(o)},ForceField('tip3p.xml'))
assert audit['passed'] and audit['fixed_original_heavy_atoms']==1
assert max(abs(x-y) for x,y in zip(result[0].value_in_unit(unit.angstrom),[1,2,3]))<1e-12
assert audit['final_energy_kJ_mol']<audit['initial_energy_kJ_mol']
assert hydrogen_geometry(water,result)['passed']
import pdbfixer
from pathlib import Path
from openmm.app import PDBFile
from scientific.receptor_repair import initialize_missing_template
template=PDBFile(str(Path(pdbfixer.__file__).resolve().parent/'templates/LYS.pdb'))
res=list(template.topology.residues())[0]
fixed={atom_key(a) for a in template.topology.atoms() if a.name in ('N','CA','C','O','CB')}
xyz=template.positions.value_in_unit(unit.nanometer)
original=[Vec3(*v) for v in xyz]
for a in template.topology.atoms():
 if atom_key(a) not in fixed:xyz[a.index]+=Vec3(2,3,4)
mock=SimpleNamespace(topology=template.topology,positions=xyz*unit.nanometer)
audit=initialize_missing_template(mock,fixed,{'template_missing_residues':[res.chain.id+':'+res.id],'template_reason':'deterministic fixture'})
assert audit[0]['attempts']==1 and len(audit[0]['template_sha256'])==64
assert {x['key'][3] for x in audit[0]['changes']}=={'CG','CD','CE','NZ'}
for a in template.topology.atoms():
 assert max(abs(x-y) for x,y in zip(mock.positions[a.index].value_in_unit(unit.nanometer),original[a.index]))<1e-10


'''
    result=subprocess.run([python,'-B','-c',script],env={**os.environ,'PYTHONPATH':str(Path(__file__).resolve().parents[1])},capture_output=True,text=True,timeout=30)
    assert result.returncode==0,result.stdout+result.stderr
