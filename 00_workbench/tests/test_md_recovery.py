import json
import os
import sys
from pathlib import Path

import pytest
from scientific import md_recovery as recovery, membrane
from scientific.ligand_identity import checked_pose, CandidateRejected
from webui import workflow
from research import md_queue


def test_timeout_and_cuda():
    assert recovery.timeout_seconds({'timeout_seconds':2,'research':{'md_task_timeout_seconds':5184000}})==5184000
    with pytest.raises(ValueError,match='CUDA'):
        recovery.cuda_binary('/opt/gmx','GPU support: OpenCL\nCUDA compiler: nvcc')
    with pytest.raises(ValueError,match='persistent'):
        recovery.cuda_binary('/work/bin/gmx','GPU support: CUDA')


def test_lease_and_replaced_booking(tmp_path):
    source=tmp_path/'work';source.mkdir()
    (source/'cont1.tpr').write_bytes(b'original input')
    backup=tmp_path/'backup'
    with recovery.Checkpoints(source,backup,'cont1','cont1.tpr') as guard:
        with pytest.raises(BlockingIOError):
            with recovery.Checkpoints(source,backup,'cont1','cont1.tpr'):
                pass
        (source/'cont1.part0002.cpt').write_bytes(b'own checkpoint')
        (source/'cont10.cpt').write_bytes(b'unrelated')
        guard.snapshot()
        manifest=json.loads((guard.dest/'manifest.json').read_text())
        assert set(manifest['files'])=={'cont1.part0002.cpt','cont1.tpr'}
        source.rename(tmp_path/'old')
        source.mkdir()
        (source/'cont1.part0002.cpt').write_bytes(b'next booking')
        with pytest.raises(RuntimeError,match='replaced'):
            guard.snapshot()
        assert (guard.dest/'cont1.part0002.cpt').read_bytes()==b'own checkpoint'


def test_booking_reuses_same_directory_inode(tmp_path):
    work=tmp_path/'work';work.mkdir();(work/'a.tpr').write_bytes(b'original')
    with recovery.Checkpoints(work,tmp_path/'backup','a','a.tpr') as guard:
        (work/'.md-task-id').write_text('0'*32)
        (work/'a.cpt').write_bytes(b'next booking')
        with pytest.raises(RuntimeError,match='booking identity'):
            guard.snapshot()
        assert not (guard.dest/'a.cpt').exists()

def test_disk_dispatch_and_governor(tmp_path,monkeypatch):
    monkeypatch.setenv('YUANHE_MD_BACKUP_ROOT',str(tmp_path/'backup'))
    monkeypatch.setattr(recovery,'persistent',Path)
    monkeypatch.setattr(recovery,'space',lambda path:119.99)
    with pytest.raises(RuntimeError,match='120 GiB'):
        recovery.supervised(['missing-engine'],tmp_path,{},'x','x.tpr')


def test_pose_and_batch(tmp_path,monkeypatch):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m=Chem.AddHs(Chem.MolFromSmiles('CCO'))
    AllChem.EmbedMolecule(m,randomSeed=17)
    sdf=(Chem.MolToMolBlock(m)+'\n$$$$\n').encode()
    assert checked_pose('OCC',sdf)
    with pytest.raises(CandidateRejected,match='connectivity_or_bond_order'):
        checked_pose('COC',sdf)
    def build_one(d,c,p,out):
        if p['compound_id']=='bad':raise CandidateRejected('force_plateau')
        if p['compound_id']=='env':raise RuntimeError('GPU failure')
        return {'system_id':'MD_ok'}
    monkeypatch.setattr(membrane,'build_one',build_one)
    result=membrane.build(tmp_path,{},dict(compound_id='bad',compound_ids=['bad','good']),tmp_path)
    assert [r['status'] for r in result['candidates']]==['skipped','built']
    other=tmp_path/'other';other.mkdir()
    with pytest.raises(RuntimeError,match='GPU failure'):
        membrane.build(tmp_path,{},dict(compound_id='env',compound_ids=['env','good']),other)


def test_optking_progress_and_stall():
    sys.path.insert(0,str(workflow.ROOT/'05_molecular_dynamics'))
    from modules.parameterization.qm_monitor import ROW,plateau
    match=ROW.match('    158    -478.28217433   -5.0e-06 o    2.72e-02      1.11e-02      1.47e-01      4.35e-02    ~')
    assert float(match[2])==0.0272
    assert plateau([(i,.0272) for i in range(30)])
    assert not plateau([(i,.0272) for i in range(29)])
    assert not plateau([(i,.0272*.98**i) for i in range(30)])
    assert not plateau([(i,1.5e-5) for i in range(30)])


def test_qm_worker_is_stopped_on_high_force_plateau(tmp_path,monkeypatch):
    sys.path.insert(0,str(workflow.ROOT/'05_molecular_dynamics'))
    from modules.parameterization import qm_monitor
    from types import SimpleNamespace
    monkeypatch.setattr(qm_monitor.shutil,'disk_usage',lambda path:SimpleNamespace(free=200*1024**3))
    script="import time,pathlib; pathlib.Path('psi4.log').write_text(''.join(f'{i} -1.0 -5e-6 o 0.0272 0.01 0.04 0.03 ~\\n' for i in range(1,31))); time.sleep(40)"
    monkeypatch.chdir(tmp_path)
    with (tmp_path/'driver.log').open('w') as log,pytest.raises(qm_monitor.NonConverged,match='force_plateau'):
        qm_monitor.run_worker([sys.executable,'-c',script],tmp_path,log,{**os.environ,'PSI_SCRATCH':str(tmp_path)})
    assert json.loads((tmp_path/'optimization.json').read_text())['status']=='force_plateau'
    assert not (tmp_path/'charges.json').exists()

def test_cluster_order_requires_sequence_not_only_elements(tmp_path):
    from scientific.ligand_identity import cluster_atom_order
    pdb=tmp_path/'cluster.pdb';itp=tmp_path/'ligand.itp'
    pdb.write_text('HETATM    1  C1  LIG A   1       1.000   1.000   1.000  1.00  0.00           C\nHETATM    2  C2  LIG A   1       2.000   1.000   1.000  1.00  0.00           C\n')
    itp.write_text('[ atoms ]\n1 c3 1 LIG C1 1 0 12\n2 c3 1 LIG C2 2 0 12\n')
    assert cluster_atom_order(pdb,itp)==['C1','C2']
    itp.write_text('[ atoms ]\n1 c3 1 LIG C2 1 0 12\n2 c3 1 LIG C1 2 0 12\n')
    with pytest.raises(ValueError,match='order'):cluster_atom_order(pdb,itp)

def test_package_retry_preserves_earlier_runtime(tmp_path):
    root=tmp_path/'standalone_md'
    md_queue.copy_runtime_package(root)
    old=root/'scientific/membrane.py'
    old.write_text('# older version')
    updated=md_queue.copy_runtime_package(root)
    assert updated!=root and old.read_text()=='# older version'
    assert (updated/'05_molecular_dynamics/modules/analysis/research.py').exists()
