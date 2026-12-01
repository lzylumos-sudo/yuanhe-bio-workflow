from pathlib import Path

import pytest

from research import md_queue
from scientific import membrane
from scientific.ligand_identity import CandidateRejected
from webui import studio, workflow


def test_failed_batch_keeps_candidate_state_and_evidence(tmp_path, monkeypatch):
    operation = tmp_path / 'operations' / 'batch'
    operation.mkdir(parents=True)
    invoked = []

    def build_candidate(run, config, parameters, output):
        compound = parameters['compound_id']
        invoked.append(compound)
        system_id = 'MD_' + compound
        system = run / 'md_systems' / system_id / 'system.json'
        workflow.atomic(system, {'id': system_id, 'compound_id': compound,
                                 'status': 'building', 'pose_hash': 'input-hash'})
        workflow.atomic(output / 'result.json', {'system_id': system_id})
        if compound == 'unconverged':
            raise CandidateRejected('force_plateau')
        if compound == 'environment':
            raise RuntimeError('AmberTools unavailable')
        workflow.atomic(system, {**workflow.read(system), 'status': 'built'})
        return {'system_id': system_id}

    monkeypatch.setattr(membrane, 'build_one', build_candidate)
    selection = ['good', 'unconverged', 'environment', 'unstarted']
    with pytest.raises(RuntimeError, match='AmberTools unavailable'):
        membrane.build(tmp_path, {}, {'compound_ids': selection}, operation)

    assert invoked == selection[:3]
    batch = workflow.read(operation / 'batch.json')
    assert batch['planned'] == 4
    assert [(row['compound_id'], row['status']) for row in batch['candidates']] == [
        ('good', 'built'), ('unconverged', 'skipped'), ('environment', 'failed')]
    failed = workflow.read(tmp_path / 'md_systems/MD_environment/system.json')
    assert failed['status'] == 'failed' and failed['pose_hash'] == 'input-hash'
    assert failed['error'] == 'AmberTools unavailable'
    assert workflow.read(tmp_path / 'md_systems/MD_unconverged/system.json')['status'] == 'skipped'
    retry = studio.md_build_budget([failed], {'compound_id': 'environment',
                                   'rebuild_failed': True, 'rebuild_reason': 'Tools restored'}, 1)
    assert retry['rebuild_of'] == ['MD_environment']
    workflow.atomic(operation / 'operation.json', {'kind': 'md_build', 'status': 'failed'})
    monkeypatch.setattr(studio, 'config', lambda rid: (tmp_path, {}))
    assert studio.operations('fixture')[0]['result'] == batch


def test_queue_finalizes_completed_system_with_pending_gpu_work(tmp_path, monkeypatch):
    output = tmp_path / 'gromacs'
    output.mkdir()
    for system in ('MD_ready', 'MD_pending'):
        workflow.atomic(tmp_path / 'md_systems' / system / 'system.json', {
            'compound_id': system, 'status': 'built', 'parameters': {'production_ns': 0.01}})
    progress = {phase: {'status': 'completed', 'files': {'x': 'hash'}} for phase in md_queue.PHASES}
    workflow.atomic(tmp_path / 'md_systems/MD_ready/progress.json', {'phases': progress})
    config = {'research': {'md_limit': 2, 'md_production_ns': 0.01, 'md_concurrency': 1,
                           'md_task_timeout_seconds': 60, 'disk_reserve_gb': 0},
              'md_system_ids': ['MD_pending', 'MD_ready'], 'gromacs_system_reviewed': True}
    monkeypatch.setattr(md_queue, 'detect', lambda path: {'gpus': []})
    monkeypatch.setattr(md_queue, 'gpu_lease', lambda gpu: pytest.fail('No GPU is available'))
    monkeypatch.setattr(md_queue, 'copy_runtime_package', lambda path: path)
    requests = []

    def finalize(command, **kwargs):
        request = workflow.read(Path(command[-1]))
        requests.append((request['system_id'], request['finalize_only']))
        assert kwargs['env']['CUDA_VISIBLE_DEVICES'] == ''
        workflow.atomic(Path(request['response']), {'compound_id': 'MD_ready', 'production_end_ns': 0.01,
            'quality_observations': {'finite_trajectory': True, 'constraint_warnings': False}})

    monkeypatch.setattr(md_queue.subprocess, 'run', finalize)
    with pytest.raises(ValueError, match='MD remains queued'):
        md_queue.run(tmp_path, config, output)
    assert requests == [('MD_ready', True)]
    state = workflow.read(tmp_path / 'md_queue.json')['tasks']
    assert state['MD_ready']['status'] == 'md_completed'
    assert state['MD_pending']['status'] == 'queued'
    assert workflow.read(output / 'systems.json')[0]['cpu_finalization'] is True
