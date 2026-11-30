"""Stage a verified GROMACS backup and resume it under the MD supervisor."""
import argparse
import fcntl
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / '00_workbench'))
from scientific import artifacts, md_recovery


def restore(backup, target, checkpoint, gmx):
    backup, target = Path(backup).resolve(), Path(target).resolve()
    files = artifacts.read(backup / 'manifest.json')['files']
    tprs = [name for name in files if name.endswith('.tpr')]
    if len(tprs) != 1 or checkpoint not in files or not checkpoint.endswith('.cpt'):
        raise ValueError('Choose one checkpoint recorded with the original TPR')
    gmx = str(md_recovery.check_cuda(gmx))
    if target.exists():
        raise ValueError('Recovery destination must be new')
    target.parent.mkdir(parents=True, exist_ok=True)
    command = [sys.executable, str(Path(__file__).resolve()), '--resume', str(target)]
    with tempfile.TemporaryDirectory(dir=target.parent) as stage:
        folder = Path(stage) / 'recovered'
        folder.mkdir()
        for name in (tprs[0], checkpoint):
            if Path(name).name != name:
                raise ValueError('Unexpected artifact path')
            for version in (name, name + '.previous'):
                if not (backup / version).is_file():
                    continue
                shutil.copyfile(artifacts.within(backup, version), folder / name)
                if artifacts.digest(folder / name) == files[name]:
                    break
            else:
                raise ValueError('Backup hash mismatch: ' + name)
        artifacts.atomic(folder / 'recovery.json', {
            'source': str(backup), 'files': {k: files[k] for k in (tprs[0], checkpoint)},
            'gmx': gmx, 'argv': command,
        })
        folder.rename(target)
    return command


def dump_fields(gmx, option, path, keys):
    """Read integer metadata without holding the complete topology or coordinates in memory."""
    fields = {}
    with tempfile.TemporaryFile() as errors:
        with subprocess.Popen([gmx, 'dump', option, str(path)], stdout=subprocess.PIPE, stderr=errors) as proc:
            for line in proc.stdout:
                key, sep, value = line.partition(b'=')
                name = key.strip().decode('ascii', 'replace')
                if sep and name in keys:
                    fields[name] = int(value.strip())
                    if len(fields) == len(keys):
                        while proc.stdout.read(1 << 20):
                            pass
                        break
            if proc.wait() or len(fields) != len(keys):
                errors.seek(0)
                raise ValueError('Unreadable GROMACS metadata in ' + path.name + ': ' +
                                 errors.read(4096).decode(errors='replace'))
    return tuple(fields[key] for key in keys)


def latest_checkpoint(gmx, paths, first, final, rejected):
    readable = []
    for path in dict.fromkeys(paths):
        try:
            step, part = dump_fields(gmx, '-cp', path, ('step', 'simulation part #'))
            if step < first or (final is not None and step > final) or part < 1:
                raise ValueError('Checkpoint metadata falls outside the restored plan')
            readable.append((step, part, path))
        except (OSError, ValueError) as exc:
            rejected[str(path)] = str(exc)
    if not readable:
        raise ValueError('No readable checkpoint for the restored plan: ' + str(rejected))
    return max(readable)


def checkpoint_files(folder):
    pattern = r'continued(?:\.part\d+)?(?:_prev)?\.cpt'
    return [p for p in folder.glob('continued*.cpt') if re.fullmatch(pattern, p.name)]


def segment_finished(checkpoint, part):
    log = checkpoint.parent / f'continued.part{part:04d}.log'
    if not log.is_file():
        return False
    with log.open(errors='replace') as stream:
        return any('Finished mdrun' in line for line in stream)


def resume(target, runtime=None, timeout=None, gmx=None):
    target = md_recovery.persistent(target)
    record = artifacts.read(target / 'recovery.json')
    # Older staged recoveries recorded the executable as argv[0].
    config = artifacts.read(runtime) if runtime is not None else artifacts.read(ROOT / 'deployment/runtime.json', {})
    if config is None:
        raise ValueError('Missing recovery runtime configuration: ' + str(runtime))
    engine = gmx or (config.get('gmx') if runtime is not None else None) or record.get('gmx') or record['argv'][0]
    gmx = str(md_recovery.check_cuda(engine))
    config = {**config, 'md_task_timeout_seconds': timeout if timeout is not None else md_recovery.timeout_seconds(config)}
    config.pop('research', None)
    md_recovery.timeout_seconds(config)
    seeds = {}
    for name, digest in record['files'].items():
        path = artifacts.within(target, name)
        if path.name != name or artifacts.digest(path) != digest:
            raise ValueError('Restored input changed: ' + name)
        seeds[path.suffix] = path
    with (target / '.recovery.lock').open('a+') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        tpr = seeds['.tpr']
        first, steps = dump_fields(gmx, '-s', tpr, ('init-step', 'nsteps'))
        final = None if steps < 0 else first + steps
        segments = target / 'segments'
        segments.mkdir(exist_ok=True)
        prior = sorted(p for p in segments.iterdir() if p.is_dir() and p.name.isdecimal())
        # Legacy staged directories may have already run one or more bare continued.partN segments.
        candidates = [seeds['.cpt'], *checkpoint_files(target)]
        for attempt in prior:
            candidates.extend(checkpoint_files(attempt))
        rejected = {}
        step, part, checkpoint = latest_checkpoint(gmx, candidates, first, final, rejected)
        state = {'checkpoint': str(checkpoint.relative_to(target)), 'step': step, 'simulation_part': part,
                 'target_step': final, 'unusable_checkpoints': rejected}
        def save(status, **extra):
            value = {**state, **extra, 'status': status}
            artifacts.atomic(target / 'resume.json', value)
            return value
        if step == final:
            return save('completed' if segment_finished(checkpoint, part) else 'checkpoint_at_target')
        number = max((int(p.name) for p in prior), default=0) + 1
        attempt = segments / str(number)
        attempt.mkdir()
        os.link(tpr, attempt / tpr.name)
        argv = [gmx, 'mdrun', '-s', tpr.name, '-cpi', str(checkpoint), '-deffnm', 'continued',
                '-noappend', '-nb', 'gpu', '-cpt', '1']
        state['attempt'] = number
        save('running')
        try:
            with (attempt / 'execution.log').open('ab') as log:
                code = md_recovery.supervised(argv, attempt, config, 'continued', tpr.name,
                                              stdout=log, stderr=subprocess.STDOUT,
                                              pass_fds=(*artifacts.lease_fds(), lock.fileno()))
            if code:
                raise RuntimeError('GROMACS exited with status ' + str(code) + '; inspect ' + str(attempt / 'execution.log'))
            checkpoints = checkpoint_files(attempt)
            if not checkpoints:
                raise RuntimeError('GROMACS ended without writing a continuation checkpoint')
            end, new_part, last = latest_checkpoint(gmx, checkpoints, step, final, rejected)
            if end < step or new_part <= part or (final is not None and end > final):
                raise ValueError('Continuation checkpoint is inconsistent with the restored input')
            state.update(checkpoint=str(last.relative_to(target)), step=end, simulation_part=new_part)
            if end == final and not segment_finished(last, new_part):
                raise RuntimeError('The final continuation segment has no Finished mdrun marker')
            return save('completed' if end == final else 'interrupted')
        except Exception as exc:
            available = checkpoint_files(attempt)
            if available:
                try:
                    end, new_part, last = latest_checkpoint(gmx, available, step, final, rejected)
                    state.update(checkpoint=str(last.relative_to(target)), step=end, simulation_part=new_part)
                except ValueError:
                    pass  # Individual diagnostics are retained under unusable_checkpoints.
            save('interrupted', error=str(exc))
            raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('backup', type=Path, nargs='?')
    parser.add_argument('destination', type=Path, nargs='?')
    parser.add_argument('--checkpoint')
    parser.add_argument('--gmx')
    parser.add_argument('--resume', type=Path, metavar='STAGED_DIRECTORY')
    parser.add_argument('--runtime', type=Path)
    parser.add_argument('--md-timeout-seconds', type=int)
    args = parser.parse_args()
    if args.resume:
        if args.backup or args.destination or args.checkpoint:
            parser.error('Use --resume with the staged directory only')
        state = resume(args.resume, runtime=args.runtime, timeout=args.md_timeout_seconds, gmx=args.gmx)
        print(state)
        sys.exit(0 if state['status'] in {'completed', 'checkpoint_at_target'} else 1)
    if not all((args.backup, args.destination, args.checkpoint, args.gmx)):
        parser.error('Supply BACKUP NEW_DIRECTORY --checkpoint NAME.cpt --gmx PATH')
    command = restore(args.backup, args.destination, args.checkpoint, args.gmx)
    if args.runtime is not None:
        command.extend(['--runtime', str(args.runtime.resolve())])
    if args.md_timeout_seconds is not None:
        command.extend(['--md-timeout-seconds', str(args.md_timeout_seconds)])
    print(shlex.join(command))
