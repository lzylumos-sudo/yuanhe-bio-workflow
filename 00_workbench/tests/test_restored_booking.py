import importlib.util
import json
import sys
from pathlib import Path

import pytest


path = Path(__file__).resolve().parents[2] / 'deployment/restore_md_checkpoint.py'
spec = importlib.util.spec_from_file_location('restore_md_checkpoint', path)
booking = importlib.util.module_from_spec(spec)
spec.loader.exec_module(booking)
artifacts, md_recovery = booking.artifacts, booking.md_recovery


def test_restart_again_from_numbered_checkpoint(tmp_path, monkeypatch):
    monkeypatch.setattr(md_recovery, 'persistent', lambda p: Path(p).resolve())
    monkeypatch.setattr(md_recovery, 'space', lambda path: 200)
    source = tmp_path / 'old-backup'
    source.mkdir()
    tpr = source / 'production.tpr'
    seed = source / 'cont1.cpt'
    tpr.write_text('init-step = 0\nnsteps = 20\n')
    seed.write_text('step = 10\nsimulation part # = 3\n')
    artifacts.atomic(source / 'manifest.json', {'files': {p.name: artifacts.digest(p) for p in (tpr, seed)}})
    seed.rename(source / (seed.name + '.previous'))
    engine = tmp_path / 'gmx'
    engine.write_text(f'#!{sys.executable}\n' + """
from pathlib import Path
import sys
args = sys.argv[1:]
if args == ['--version']:
    print('GPU support: CUDA')
elif args[0] == 'dump':
    print(Path(args[2]).read_text())
else:
    assert args[0] == 'mdrun' and '-noappend' in args
    seed = Path(args[args.index('-cpi')+1]).read_text()
    part = int(seed.split('simulation part # = ')[1]) + 1
    prefix = 'continued.part%04d' % part
    first = part == 4
    name = prefix + '.cpt' if first else 'continued.cpt'
    Path(name).write_text(f'step = {15 if first else 20}\\nsimulation part # = {part}\\n')
    Path(prefix + '.log').write_text('stopped' if first else 'Finished mdrun')
    sys.exit(1 if first else 0)
""")
    engine.chmod(0o755)
    target = tmp_path / 'restored'
    command = booking.restore(source, target, seed.name, engine)
    assert '--resume' in command
    backup_root = tmp_path / 'new-backup'
    runtime = tmp_path / 'runtime.json'
    artifacts.atomic(runtime, {'research': {'md_task_timeout_seconds': 400}, 'md_backup_root': str(backup_root)})
    with pytest.raises(RuntimeError, match='exited with status 1'):
        booking.resume(target, runtime=runtime)
    first = target / 'segments/1'
    first_run = artifacts.read(first / 'continued.runtime.json')
    assert first_run['timeout_seconds'] == 400
    assert (Path(first_run['backup']) / 'continued.part0004.cpt').is_file()
    interrupted = artifacts.read(target / 'resume.json')
    assert interrupted['status'] == 'interrupted' and interrupted['step'] == 15
    truncated = first / 'continued.cpt'
    truncated.write_bytes(b'truncated checkpoint')
    done = booking.resume(target, runtime=runtime, timeout=500)
    assert done['status'] == 'completed' and done['step'] == 20 and done['simulation_part'] == 5
    assert 'Unreadable' in done['unusable_checkpoints'][str(truncated)]
    assert truncated.read_bytes() == b'truncated checkpoint'
    second_run = artifacts.read(target / 'segments/2/continued.runtime.json')
    assert second_run['timeout_seconds'] == 500
    assert str(first / 'continued.part0004.cpt') in second_run['argv']
    assert json.loads((Path(second_run['backup']) / 'manifest.json').read_text())['files']['continued.cpt']
    assert booking.resume(target, runtime=runtime)['status'] == 'completed'
    assert len(list((target / 'segments').iterdir())) == 2


def test_legacy_restored_checkpoint_already_at_target(tmp_path, monkeypatch):
    monkeypatch.setattr(md_recovery, 'persistent', Path)
    monkeypatch.setattr(md_recovery, 'check_cuda', lambda engine: engine)
    monkeypatch.setattr(booking, 'dump_fields', lambda engine, opt, path, keys: (0, 70) if opt == '-s' else (70, 9))
    for name in ('old.tpr', 'old.cpt'):
        (tmp_path / name).write_bytes(name.encode())
    files = {p.name: artifacts.digest(p) for p in tmp_path.iterdir()}
    artifacts.atomic(tmp_path / 'recovery.json', {'files': files, 'argv': ['/old/gmx', 'mdrun']})
    assert booking.resume(tmp_path)['status'] == 'checkpoint_at_target'
    (tmp_path / 'old.cpt').write_bytes(b'changed')
    with pytest.raises(ValueError, match='Restored input changed'):
        booking.resume(tmp_path)
