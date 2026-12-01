"""A checkpoint-bound continuation of a completed research system, in its own directory."""
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import tempfile

from . import artifacts as a
from . import prepared_md


def bind(d, cfg, system_id, extension_ns):
    from webui.studio import md_evidence_file, md_evidence_json, md_evidence_source
    from .membrane import check_completion, phase_resume_status
    if not isinstance(system_id,str) or not system_id:
        raise ValueError('Select a completed research system')
    if type(extension_ns) not in (int, float) or not math.isfinite(extension_ns) or not .001 <= extension_ns <= 1000:
        raise ValueError('Extension must be between 0.001 and 1000 ns')
    folder, inherited = md_evidence_source(d, system_id)
    meta = md_evidence_json(folder, 'system.json', inherited, {})
    if meta.get('status') != 'completed' or meta.get('id') != system_id:
        raise ValueError('Select a completed research system')
    progress = md_evidence_json(folder, 'progress.json', inherited, {})
    phase = progress.get('phases', {}).get('production', {})
    files = phase.get('files', {})
    names = ['production.tpr', 'production.cpt', 'production.mdp', 'production.log']
    if phase.get('status') != 'completed' or not all(files.get(name) for name in names):
        raise ValueError('Completed production lacks recorded TPR, checkpoint, protocol or log evidence')
    for name in names:
        if a.digest(md_evidence_file(folder, name, inherited)) != files[name]:
            raise ValueError('Completed production artifact changed: '+name)
    if phase.get('tpr_sha256') != files['production.tpr']:
        raise ValueError('Completed production TPR identity differs')
    state = phase_resume_status(folder, cfg['gmx'])
    if state['action'] != 'completed' or state.get('step_source') != 'checkpoint':
        raise ValueError(state.get('reason') or 'A verified final production checkpoint is required')
    recipe = (folder/'production.mdp').read_text()
    check_completion(folder, 'production', recipe)
    parent = {'run_id':d.name, 'source_run':inherited['source_run'] if inherited else d.name,
              'system_id':system_id, 'compound_id':meta.get('compound_id'), 'pose_id':meta.get('pose_id'),
              'extension_ns':float(extension_ns), 'final_step':state['step'],
              'files':{name:files[name] for name in names}}
    identity = hashlib.sha256(json.dumps(parent, sort_keys=True).encode()).hexdigest()[:24]
    return {'extension_id':identity, 'parent':parent}


def stage_checkpoint(source, target, expected):
    if not target.exists():
        with tempfile.TemporaryDirectory(dir=target.parent) as staged:
            copy = Path(staged)/target.name
            shutil.copyfile(source, copy)
            if a.digest(copy) != expected:
                raise ValueError('Parent checkpoint changed while staging')
            copy.replace(target)
    if a.digest(target) != expected:
        raise ValueError('Staged parent checkpoint changed')


def run(d, cfg, payload, out):
    from webui.studio import md_evidence_source
    parent = payload['parent']
    freeze = bind(d, cfg, parent['system_id'], parent['extension_ns'])
    if parent != freeze['parent'] or payload['extension_id'] != freeze['extension_id']:
        raise ValueError('Research continuation parent changed after launch')
    source, _ = md_evidence_source(d, parent['system_id'])
    work = d/'md_extensions'/freeze['extension_id']
    work.mkdir(parents=True, exist_ok=True)
    receipt = work/'research_parent.json'
    if receipt.exists() and a.read(receipt) != parent:
        raise ValueError('Research continuation already belongs to another source')
    a.atomic(receipt, parent)
    checkpoint = work/'production.cpt'
    stage_checkpoint(source/'production.cpt', checkpoint, parent['files']['production.cpt'])
    dump = prepared_md.capture([cfg['gmx'],'dump','-s',source/'production.tpr'],work,'parent_tpr.txt')
    initial = prepared_md.value(dump,'init-step',int)
    final = initial+prepared_md.value(dump,'nsteps',int)
    if final != parent['final_step']:
        raise ValueError('Research TPR final step differs from its completed checkpoint')
    end = prepared_md.value(dump,'tinit')+final*prepared_md.value(dump,'dt')
    previous = {'files':{k:parent['files'][k] for k in ('production.tpr','production.cpt')},
                'plan':{'final_step':final,'final_time_ps':end}}
    threads = int(os.environ.get('YUANHE_MD_THREADS') or os.environ.get('OMP_NUM_THREADS','12'))
    params = {'device':'gpu','threads':threads}
    result = prepared_md.run(d,cfg,params,source/'production.tpr',parent['extension_ns'],folder=work,research_parent=previous)
    return {'extension_id':freeze['extension_id'], 'system_id':parent['system_id'],
            'completion':str((work/'continuation/completion.json').relative_to(d)),
            'completion_sha256':a.digest(work/'continuation/completion.json'),
            'plan':result['plan'], 'candidate_qualification_changed':False}
