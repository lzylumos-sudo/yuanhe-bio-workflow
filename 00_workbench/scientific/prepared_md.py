"""Run an explicitly reviewed, self-contained TPR; do not infer molecular qualification."""
import math
import os
import re
import shutil
import subprocess
from pathlib import Path
from . import artifacts as a
from . import md_recovery as recovery


def capture(argv, folder, name, timeout=120):
    proc = subprocess.run([str(x) for x in argv], cwd=folder, capture_output=True, text=True,
                          errors='replace', timeout=timeout, pass_fds=a.lease_fds())
    text = proc.stdout+'\n'+proc.stderr
    (folder/name).write_text(text, encoding='utf-8')
    if proc.returncode:
        raise RuntimeError('GROMACS command failed; inspect '+name)
    return text


def value(text, name, cast=float):
    m = re.search(r'^\s*'+re.escape(name)+r'\s*=\s*(\S+)', text, re.M)
    if not m:
        raise ValueError('TPR metadata missing: '+name)
    return cast(m[1])


def run(d, cfg, params, source, extension_ns=None, folder=None):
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
        previous = a.read(parent/'completion.json', {})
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
        if not (folder/'production.tpr').exists():
            capture([gmx,'convert-tpr','-s',parent/'production.tpr','-extend',str(extension_ns*1000),'-o','extended.tpr'],folder,'convert.txt')
            (folder/'extended.tpr').replace(folder/'production.tpr')
            a.atomic(folder/'extended_input.json',{'sha256':a.digest(folder/'production.tpr')})
        if a.read(folder/'extended_input.json',{}).get('sha256')!=a.digest(folder/'production.tpr'):
            raise ValueError('Extended TPR changed or staging was interrupted')
    print('Inspecting the uploaded production input', flush=True)
    dump = capture([gmx, 'dump', '-s', 'production.tpr'], folder, 'tpr_dump.txt')
    steps = value(dump, 'nsteps', int); initial = value(dump, 'init-step', int)
    dt = value(dump, 'dt'); tinit = value(dump, 'tinit')
    if steps <= 0 or initial < 0 or not math.isfinite(dt) or dt <= 0 or not math.isfinite(tinit):
        raise ValueError('A finite, bounded dynamics TPR is required')
    if value(dump, 'integrator', str) not in {'md', 'md-vv', 'md-vv-avek', 'sd', 'bd'}:
        raise ValueError('Upload a production dynamics TPR, not an energy minimization input')
    if value(dump, 'nstxout-compressed', int) <= 0:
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
            return done
        raise ValueError('Completed MD artifacts changed')
    argv = [gmx, 'mdrun', '-s', 'production.tpr', '-deffnm', prefix,
            '-ntmpi', '1', '-ntomp', str(params['threads']), '-nb', params['device'], '-cpt', '1']
    if initial_cpt:
        current = folder/(prefix+'.cpt')
        argv += ['-cpi', str(current if current.is_file() else initial_cpt), '-noappend']
    elif (folder/'production.cpt').exists():
        argv += ['-cpi', 'production.cpt', '-append']
    elif (folder/'production.log').exists():
        raise ValueError('Interrupted output has no checkpoint; preserve this job and create a new one')
    # The worker process group and inherited lease also cover this child.
    print('Running GROMACS: '+str(plan['final_step'])+' planned final steps', flush=True)
    with (folder/'execution.log').open('a', encoding='utf-8') as log:
        options = dict(stdout=log, stderr=subprocess.STDOUT, pass_fds=a.lease_fds(),
                       env={**os.environ, 'OMP_NUM_THREADS': str(params['threads'])})
        if params['device'] == 'cpu' and not initial_cpt:
            status = subprocess.run(argv, cwd=folder, timeout=recovery.timeout_seconds(cfg), **options).returncode
        else:
            status = recovery.supervised(argv, folder, cfg, prefix, 'production.tpr', **options)
    if status:
        raise RuntimeError('MD execution failed; inspect execution.log and retained checkpoint')
    logs = sorted(folder.glob(prefix+'.part*.log'),key=lambda p:int(p.stem.split('.part')[-1])) if initial_cpt else [folder/'production.log']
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
    checkpoint = capture([gmx, 'dump', '-cp', prefix+'.cpt'], folder, 'checkpoint_audit.txt')
    if value(checkpoint, 'step', int) != plan['final_step']:
        raise RuntimeError('Final checkpoint does not match planned completion')
    capture([gmx, 'check', '-f', last+'.xtc'], folder, 'trajectory_check.txt')
    required = ['production.tpr', last+'.gro', prefix+'.cpt', 'checkpoint_audit.txt', 'trajectory_check.txt', 'plan.json']
    for path in logs:
        required.extend(path.stem+ext for ext in ('.log','.xtc','.edr'))
    done = {'status': 'completed', 'scope': 'prepared-input MD execution acceptance',
            'candidate_qualified': False, 'scientific_validation': 'not_established',
            'plan': plan, 'files': {name: a.digest(folder/name) for name in required}}
    a.atomic(folder/'completion.json', done)
    print('Completed: final step, time, checkpoint and trajectory verified', flush=True)
    return done
