import json
import os
import hashlib
import sys
from pathlib import Path

import pytest

from scientific import artifacts, md_recovery, prepared_md


def test_gromacs_capture_accepts_long_md_timeout_and_retains_both_streams(tmp_path):
    command = [sys.executable,'-c',"import sys; print('frames'); print('diagnostics',file=sys.stderr)"]
    text = prepared_md.capture(command,tmp_path,'long_check.txt',timeout=5184000)
    assert text == 'frames\n\ndiagnostics\n' == (tmp_path/'long_check.txt').read_text()


def test_watcher_rejects_in_place_replacement_with_same_size_and_mtime(tmp_path):
    source = tmp_path/'job'
    source.mkdir()
    tpr = source/'production.tpr'
    tpr.write_bytes(b'original')
    cpt = source/'production.cpt'
    cpt.write_bytes(b'first checkpoint')
    with md_recovery.Checkpoints(source,tmp_path/'backup','production',tpr.name) as watcher:
        watcher.snapshot()
        original = tpr.stat()
        tpr.write_bytes(b'replaced')
        os.utime(tpr, ns=(original.st_atime_ns,original.st_mtime_ns))
        assert tpr.stat().st_ino == original.st_ino
        cpt.write_bytes(b'other booking')
        with pytest.raises(RuntimeError, match='booking identity'):
            watcher.snapshot()
        assert (watcher.dest/cpt.name).read_bytes() == b'first checkpoint'
        assert (watcher.dest/tpr.name).read_bytes() == b'original'


@pytest.mark.parametrize('prior', ['old_file', 'record_only', 'new', 'bad_old_file', 'bad_record'])
def test_interrupted_extension_staging(tmp_path, monkeypatch, prior):
    parent = tmp_path/'prepared_md'
    folder = parent/'continuation'
    folder.mkdir(parents=True)
    (parent/'production.tpr').write_bytes(b'parent')
    target = folder/'production.tpr'
    record = folder/'extended_input.json'
    expected = b'extended from parent to 1100 ps'
    generated = []

    def convert(argv, cwd, log):
        assert argv[1] == 'convert-tpr'
        assert Path(argv[3]).read_bytes() == b'parent'
        assert argv[4:6] == ['-extend','100.0']
        assert cwd == folder
        Path(argv[-1]).write_bytes(expected)
        generated.append(log)

    monkeypatch.setattr(prepared_md,'capture',convert)
    if prior in {'old_file','bad_old_file'}:
        target.write_bytes(expected if prior == 'old_file' else b'previous evidence')
    if prior in {'record_only','bad_record'}:
        artifacts.atomic(record,{'sha256':hashlib.sha256(expected).hexdigest() if prior == 'record_only' else 'changed'})
    if prior.startswith('bad_'):
        before = {p.name:p.read_bytes() for p in folder.iterdir()}
        with pytest.raises(ValueError,match='frozen parent'):
            prepared_md.stage_extension('gmx',parent,folder,.1)
        assert {p.name:p.read_bytes() for p in folder.iterdir()} == before
        return

    prepared_md.stage_extension('gmx',parent,folder,.1)
    assert target.read_bytes() == expected
    assert json.loads(record.read_text()) == {'sha256':artifacts.digest(target)}
    prepared_md.stage_extension('gmx',parent,folder,.1)
    assert len(generated) == 1


def check_output(first, last, frames):
    return (f'Reading frame 0 time {first:.3f}\nLast frame {frames-1} time {last:.3f}\n'
            f'Item #frames Timestep (ps)\nCoords {frames} 1\n')


@pytest.mark.parametrize('damage', [None,'missing','truncated','early_tail','interior_gap','last_short'])
def test_all_continuation_parts_are_checked(tmp_path, monkeypatch, damage):
    logs = [tmp_path/f'cont1.part{i:04d}.log' for i in (2,3)]
    for log in logs:
        log.write_text('')
        log.with_suffix('.xtc').write_bytes(b'segment')
    frames = {logs[0].with_suffix('.xtc').name:check_output(10,14,5),
              logs[1].with_suffix('.xtc').name:check_output(13,16,4)}
    if damage == 'missing':
        logs[0].with_suffix('.xtc').unlink()
    elif damage == 'truncated':
        frames[logs[0].with_suffix('.xtc').name] += '\nWARNING: Incomplete frame in XTC\n'
    elif damage == 'early_tail':
        frames[logs[0].with_suffix('.xtc').name] = check_output(10,11,2)
    elif damage == 'interior_gap':
        frames[logs[0].with_suffix('.xtc').name] = check_output(10,14,4)
    elif damage == 'last_short':
        frames[logs[1].with_suffix('.xtc').name] = check_output(13,15,3)
    checked = []

    def check(argv, folder, report, timeout):
        checked.append(argv[-1])
        return frames[argv[-1]]

    monkeypatch.setattr(prepared_md,'capture',check)
    plan = dict(dt_ps=1,final_time_ps=16,final_step=16,resume_step=10,resume_time_ps=10)
    if damage:
        with pytest.raises(RuntimeError):
            prepared_md.audit_continuation('gmx',tmp_path,logs,plan,1,60)
    else:
        parts = prepared_md.audit_continuation('gmx',tmp_path,logs,plan,1,60)
        assert checked == list(frames)
        assert [p['use_before_ps'] for p in parts] == [13,None]


def test_completed_legacy_continuation_is_rechecked_without_running_md(tmp_path,monkeypatch):
    parent = tmp_path/'prepared_md'
    folder = parent/'continuation'
    folder.mkdir(parents=True)
    source = tmp_path/'input.tpr'
    source.write_bytes(b'input')
    engine = tmp_path/'gmx'
    engine.write_bytes(b'engine')
    cpt = parent/'production.cpt'
    cpt.write_bytes(b'checkpoint')
    artifacts.atomic(parent/'completion.json',{'files':{cpt.name:artifacts.digest(cpt)},
                                              'plan':{'final_step':10,'final_time_ps':10}})
    (folder/'production.tpr').write_bytes(b'extended')
    artifacts.atomic(folder/'extended_input.json',{'sha256':artifacts.digest(folder/'production.tpr')})
    files = {}
    for part in ['cont1.part0002','cont1.part0003']:
        for ext in ['.log','.xtc','.edr']:
            path = folder/(part+ext)
            path.write_bytes(b'old archive')
            files[path.name] = artifacts.digest(path)
    artifacts.atomic(folder/'completion.json',{'status':'completed','files':files})
    checked = []

    def inspect(argv,work,name,timeout=120):
        if argv[1] == '--version':
            return 'version'
        if argv[1] == 'dump':
            return 'nsteps = 15\ninit-step = 0\ndt = 1\ntinit = 0\nintegrator = md\nnstxout-compressed = 1'
        assert argv[1] == 'check'
        checked.append(argv[-1])
        result = check_output(10,13,4) if argv[-1].endswith('0002.xtc') else check_output(13,15,3)
        (work/name).write_text(result)
        return result

    monkeypatch.setattr(prepared_md,'capture',inspect)
    for _ in range(2):
        done = prepared_md.run(tmp_path,{'gmx':str(engine)},{'device':'cpu','threads':1},source,.005)
        assert len(done['trajectory_parts']) == 2
    assert checked == ['cont1.part0002.xtc','cont1.part0003.xtc']
    assert all(done['files'][name]==digest for name,digest in files.items())
