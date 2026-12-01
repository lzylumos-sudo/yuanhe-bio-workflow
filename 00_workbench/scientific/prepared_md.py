"""Run an explicitly reviewed, self-contained TPR; do not infer molecular qualification."""
import math
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from . import artifacts as a
from . import md_recovery as recovery


def capture(argv, folder, name, timeout=120):
    # Linux poll() cannot accept more than INT_MAX milliseconds while reading
    # subprocess pipes. File-backed diagnostics allow the full MD task timeout.
    with (tempfile.TemporaryFile(mode='w+',encoding='utf-8',errors='replace',dir=folder) as stdout,
          tempfile.TemporaryFile(mode='w+',encoding='utf-8',errors='replace',dir=folder) as stderr):
        proc = subprocess.run([str(x) for x in argv],cwd=folder,stdout=stdout,stderr=stderr,
                              timeout=timeout,pass_fds=a.lease_fds())
        stdout.seek(0)
        stderr.seek(0)
        text = stdout.read()+'\n'+stderr.read()
    (folder/name).write_text(text, encoding='utf-8')
    if proc.returncode:
        raise RuntimeError('GROMACS command failed; inspect '+name)
    return text


def value(text, name, cast=float):
    m = re.search(r'^\s*'+re.escape(name)+r'\s*=\s*(\S+)', text, re.M)
    if not m:
        raise ValueError('TPR metadata missing: '+name)
    return cast(m[1])


def stage_extension(gmx, parent, folder, extension_ns):
    target = folder/'production.tpr'
    record = folder/'extended_input.json'
    existing_hash = a.digest(target) if target.is_file() else None
    recorded = a.read(record)
    if recorded is not None and existing_hash is not None:
        if recorded.get('sha256') != existing_hash:
            raise ValueError('Extended TPR changed')
        return

    # Old versions could leave a TPR without a digest. Regenerate from the
    # frozen parent and verify any surviving file before adopting it.
    with tempfile.TemporaryDirectory(dir=folder) as temporary:
        staged = Path(temporary)/'extended.tpr'
        log = 'convert_recovery.txt' if record.exists() or target.exists() else 'convert.txt'
        capture([gmx,'convert-tpr','-s',parent/'production.tpr','-extend',str(extension_ns*1000),
                 '-o',staged.resolve()],folder,log)
        generated_hash = a.digest(staged)
        if ((existing_hash is not None and existing_hash != generated_hash)
                or (recorded is not None and recorded.get('sha256') != generated_hash)):
            raise ValueError('Extended TPR differs from the frozen parent and extension')
        if recorded is None:
            a.atomic(record,{'sha256':generated_hash})
        if existing_hash is None:
            staged.replace(target)


def continuation_logs(folder):
    logs = sorted(folder.glob('cont1.part*.log'),key=lambda p:int(p.stem.split('.part')[-1]))
    numbers = [int(p.stem.split('.part')[-1]) for p in logs]
    if not numbers or numbers != list(range(numbers[0],numbers[-1]+1)):
        raise RuntimeError('Missing continuation log segment')
    return logs


def continuation_checkpoint(gmx, folder, plan, *, final=False):
    """Resolve actual noappend names and task-bound backups by checkpoint step."""
    from .membrane import checkpoint_step
    pattern = re.compile(r'cont1(?:\.part\d+)?(?:_prev)?\.cpt')
    candidates = [(p,None) for p in folder.glob('cont1*.cpt') if pattern.fullmatch(p.name)]
    runtime = a.read(folder/'cont1.runtime.json',{})
    marker = folder/'.md-task-id'
    if runtime.get('backup') and marker.is_file():
        backup = Path(runtime['backup'])
        if backup.name=='cont1' and backup.parent.name==marker.read_text().strip():
            saved = a.read(backup/'manifest.json',{}).get('files',{})
            if saved.get('production.tpr')==a.digest(folder/'production.tpr'):
                candidates.extend((backup/name,sha) for name,sha in saved.items()
                                  if pattern.fullmatch(name) and (backup/name).is_file())
    choices = []
    for path,expected in candidates:
        try:
            stat=path.stat()
            if expected and a.digest(path)!=expected:
                continue
            stamp=(stat.st_dev,stat.st_ino,stat.st_size,stat.st_mtime_ns,stat.st_ctime_ns)
            step=checkpoint_step(gmx,path,stamp)
        except (OSError,subprocess.TimeoutExpired):
            continue
        if step is not None and plan['resume_step']<=step<=plan['final_step'] and (not final or step==plan['final_step']):
            choices.append((step,path.parent==folder,path.name=='cont1.cpt',path))
    return max(choices)[-1] if choices else None


def audit_continuation(gmx, folder, logs, plan, stride, timeout):
    dt = plan['dt_ps']
    interval = stride*dt
    origin = plan['final_time_ps']-plan['final_step']*dt
    next_frame = (plan['resume_step']+stride-1)//stride
    final_frame = plan['final_step']//stride
    parts = []
    for path in logs:
        trajectory = path.with_suffix('.xtc')
        if not trajectory.is_file():
            raise RuntimeError('Missing continuation trajectory: '+trajectory.name)
        report = path.stem+'.trajectory_check.txt'
        output = capture([gmx,'check','-f',trajectory.name],folder,report,timeout=timeout)
        first = re.search(r'Reading frame\s+0\s+time\s+([\d.eE+-]+)',output)
        last = re.search(r'Last frame\s+(\d+)\s+time\s+([\d.eE+-]+)',output)
        coords = re.search(r'^\s*Coords\s+(\d+)\b',output,re.M)
        damaged = re.search(r'^\s*(?:warning[^\n]*?\b)?(?:incomplete (?:frame|header)|truncat(?:ed|ion)|corrupt(?:ed|ion)|fatal error)',
                            output,re.I|re.M)
        if not first or not last or not coords or damaged or int(coords[1])!=int(last[1])+1:
            raise RuntimeError('Unreadable or incomplete continuation trajectory: '+trajectory.name)
        begin, end = float(first[1]),float(last[2])
        # gmx check prints three decimal places and XTC stores single-precision times.
        tolerance = min(interval*.49,max(.0011,max(abs(begin),abs(end))*1.2e-7))
        first_index = math.ceil((begin-origin-tolerance)/interval)
        last_index = math.floor((end-origin+tolerance)/interval)
        if (end < begin or begin < plan['resume_time_ps']-tolerance
                or end > plan['final_time_ps']+tolerance or first_index > next_frame
                or int(coords[1]) < last_index-first_index+1):
            raise RuntimeError('Missing or out-of-range continuation frames: '+trajectory.name)
        next_frame = last_index+1
        parts.append({'trajectory':trajectory.name,'check':report,'first_ps':begin,'last_ps':end,
                      'frames':int(coords[1])})
    if next_frame <= final_frame:
        raise RuntimeError('Continuation trajectory ends before the final scheduled frame')
    # Hard stops can leave frames past the saved checkpoint. The restart's
    # coordinates supersede the earlier tail starting at the first new frame.
    boundary = None
    for part in reversed(parts):
        part['use_before_ps'] = boundary
        boundary = part['first_ps'] if boundary is None else min(boundary,part['first_ps'])
    return parts


def run(d, cfg, params, source, extension_ns=None, folder=None, research_parent=None):
    folder = folder or d/'prepared_md'; folder.mkdir(exist_ok=True)
    gmx = shutil.which(cfg.get('gmx', '')) or cfg.get('gmx', '')
    if not gmx or not Path(gmx).is_file():
        raise ValueError('Configure a GROMACS executable in deployment settings')
    source_hash = a.digest(source); engine_hash = a.digest(gmx)
    identity = {'input_sha256': source_hash, 'engine_sha256': engine_hash, 'parameters': params}
    old = a.read(folder/'identity.json')
    if old and old != identity:
        raise ValueError('MD input, engine or execution settings changed; resume refused')
    if not old:
        staged = folder/'production.tpr'
        if staged.exists() and a.digest(staged)!=source_hash:
            raise ValueError('Existing production TPR differs; preserve previous output')
        if not staged.exists():shutil.copy2(source, staged)
        a.atomic(folder/'identity.json', identity)
    if a.digest(folder/'production.tpr') != source_hash:
        raise ValueError('Staged TPR changed')
    version = capture([gmx, '--version'], folder, 'engine.txt')
    if params['device'] == 'gpu':
        recovery.cuda_binary(gmx, version)
    initial_cpt = None
    prefix = 'production'
    if extension_ns is not None:
        parent = folder
        previous = research_parent if research_parent is not None else a.read(parent/'completion.json', {})
        if not previous.get('files') or any(a.digest(parent/k) != v for k,v in previous['files'].items()):
            raise ValueError('Verified completed production required for extension')
        folder = parent/'continuation'
        folder.mkdir(exist_ok=True)
        prefix = 'cont1'
        initial_cpt = parent/'production.cpt'
        frozen = {'extension_ns':extension_ns, 'parent_checkpoint':a.digest(initial_cpt), 'parent_tpr':source_hash}
        if (folder/'identity.json').exists() and a.read(folder/'identity.json') != frozen:
            raise ValueError('Continuation parameters changed')
        a.atomic(folder/'identity.json', frozen)
        stage_extension(gmx,parent,folder,extension_ns)
    print('Inspecting the uploaded production input', flush=True)
    dump = capture([gmx, 'dump', '-s', 'production.tpr'], folder, 'tpr_dump.txt')
    steps = value(dump, 'nsteps', int); initial = value(dump, 'init-step', int)
    dt = value(dump, 'dt'); tinit = value(dump, 'tinit')
    if steps <= 0 or initial < 0 or not math.isfinite(dt) or dt <= 0 or not math.isfinite(tinit):
        raise ValueError('A finite, bounded dynamics TPR is required')
    if value(dump, 'integrator', str) not in {'md', 'md-vv', 'md-vv-avek', 'sd', 'bd'}:
        raise ValueError('Upload a production dynamics TPR, not an energy minimization input')
    stride = value(dump, 'nstxout-compressed', int)
    if stride <= 0:
        raise ValueError('TPR must record a compressed trajectory')
    plan = {'initial_step': initial, 'final_step': initial+steps, 'dt_ps': dt,
            'final_time_ps': tinit+(initial+steps)*dt, 'duration_ns': steps*dt/1000}
    if initial_cpt:
        plan['resume_step'] = previous['plan']['final_step']
        plan['resume_time_ps'] = previous['plan']['final_time_ps']
        if abs(plan['final_time_ps']-plan['resume_time_ps']-extension_ns*1000) > dt:
            raise ValueError('Extended TPR duration differs from request')
    a.atomic(folder/'plan.json', plan)
    if (folder/'completion.json').exists():
        done = a.read(folder/'completion.json')
        if all(a.digest(folder/k) == v for k, v in done['files'].items()):
            if initial_cpt and not done.get('trajectory_parts'):
                logs = continuation_logs(folder)
                if any(path.stem+ext not in done['files'] for path in logs for ext in ('.log','.xtc','.edr')):
                    raise ValueError('Unexpected continuation artifact after completion')
                parts = audit_continuation(gmx,folder,logs,plan,stride,recovery.timeout_seconds(cfg))
                done['trajectory_parts'] = parts
                done['files'].update({p['check']:a.digest(folder/p['check']) for p in parts})
                a.atomic(folder/'completion.json',done)
            return done
        raise ValueError('Completed MD artifacts changed')
    argv = [gmx, 'mdrun', '-s', 'production.tpr', '-deffnm', prefix,
            '-ntmpi', '1', '-ntomp', str(params['threads']), '-nb', params['device'], '-cpt', '1']
    finalize = False
    if initial_cpt:
        current = continuation_checkpoint(gmx,folder,plan)
        if current and current==continuation_checkpoint(gmx,folder,plan,final=True):
            segments = continuation_logs(folder) if any(folder.glob('cont1.part*.log')) else []
            finalize = bool(segments and 'Finished mdrun' in segments[-1].read_text(errors='replace')
                            and all(segments[-1].with_suffix(ext).is_file() for ext in ('.gro','.xtc','.edr')))
            if not finalize:
                current=continuation_checkpoint(gmx,folder,{**plan,'final_step':plan['final_step']-1})
        if current is None and any(folder.glob('cont1.part*.log')):
            raise ValueError('Continuation output has no readable matching checkpoint; retained the existing segments')
        argv += ['-cpi', str(current or initial_cpt), '-noappend']
    elif (folder/'production.cpt').exists():
        argv += ['-cpi', 'production.cpt', '-append']
    elif (folder/'production.log').exists():
        raise ValueError('Interrupted output has no checkpoint; preserve this job and create a new one')
    # The worker process group and inherited lease also cover this child.
    print('Running GROMACS: '+str(plan['final_step'])+' planned final steps', flush=True)
    with (folder/'execution.log').open('a', encoding='utf-8') as log:
        options = dict(stdout=log, stderr=subprocess.STDOUT, pass_fds=a.lease_fds(),
                       env={**os.environ, 'OMP_NUM_THREADS': str(params['threads'])})
        if finalize:
            status=0
        elif params['device'] == 'cpu' and not initial_cpt:
            status = subprocess.run(argv, cwd=folder, timeout=recovery.timeout_seconds(cfg), **options).returncode
        else:
            status = recovery.supervised(argv, folder, cfg, prefix, 'production.tpr', **options)
    if status:
        raise RuntimeError('MD execution failed; inspect execution.log and retained checkpoint')
    logs = continuation_logs(folder) if initial_cpt else [folder/'production.log']
    if not logs:
        raise RuntimeError('Missing production log')
    last = logs[-1].stem
    log = '\n'.join(path.read_text(errors='replace') for path in logs)
    observed = re.findall(r'^\s*Step\s+Time\s*\n\s*(\d+)\s+([\d.eE+-]+)', log, re.M)
    if 'Finished mdrun' not in logs[-1].read_text(errors='replace') or not observed or int(observed[-1][0]) != plan['final_step']:
        raise RuntimeError('MD did not finish its planned final step')
    if initial_cpt and (int(observed[0][0])!=plan['resume_step'] or abs(float(observed[0][1])-plan['resume_time_ps'])>max(dt,.001)):
        raise RuntimeError('Continuation log does not start at the parent checkpoint')
    if abs(float(observed[-1][1])-plan['final_time_ps']) > max(dt, .001):
        raise RuntimeError('Final simulation time differs from the TPR plan')
    if re.search(r'Fatal error|LINCS WARNING|constraint failure|not finite|nan detected', log, re.I):
        raise RuntimeError('MD log contains a fatal or constraint warning; acceptance blocked')
    checkpoint_path = folder/(prefix+'.cpt')
    if initial_cpt:
        checkpoint_path = continuation_checkpoint(gmx,folder,plan,final=True)
        if checkpoint_path is None:
            raise RuntimeError('No continuation checkpoint matches the planned final step')
        if checkpoint_path.parent!=folder:
            restored=folder/'verified-final.cpt'
            shutil.copyfile(checkpoint_path,restored)
            checkpoint_path=restored
    checkpoint = capture([gmx, 'dump', '-cp', checkpoint_path.name], folder, 'checkpoint_audit.txt')
    if value(checkpoint, 'step', int) != plan['final_step']:
        raise RuntimeError('Final checkpoint does not match planned completion')
    parts = None
    if initial_cpt:
        parts = audit_continuation(gmx,folder,logs,plan,stride,recovery.timeout_seconds(cfg))
        shutil.copyfile(folder/parts[-1]['check'], folder/'trajectory_check.txt')
    else:
        capture([gmx,'check','-f',last+'.xtc'],folder,'trajectory_check.txt',timeout=recovery.timeout_seconds(cfg))
    required = ['production.tpr', last+'.gro', checkpoint_path.name, 'checkpoint_audit.txt', 'trajectory_check.txt', 'plan.json']
    for path in logs:
        required.extend(path.stem+ext for ext in ('.log','.xtc','.edr'))
    if parts:
        required.extend(part['check'] for part in parts)
    done = {'status': 'completed', 'scope': 'prepared-input MD execution acceptance',
            'candidate_qualified': False, 'scientific_validation': 'not_established',
            'plan': plan, 'files': {name: a.digest(folder/name) for name in required}}
    if parts:
        done['trajectory_parts'] = parts
    a.atomic(folder/'completion.json', done)
    print('Completed: final step, time, checkpoint and trajectory verified', flush=True)
    return done
