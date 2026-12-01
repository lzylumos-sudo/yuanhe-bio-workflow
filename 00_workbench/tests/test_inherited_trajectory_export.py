import hashlib
import json
import zipfile

import pytest

from webui import studio, workflow as w


@pytest.fixture
def projects(tmp_path, monkeypatch):
    monkeypatch.setattr(w, 'ROOT', tmp_path)
    monkeypatch.setattr(w, 'RUNS', tmp_path / 'runs')
    monkeypatch.setattr(w, '_active', {})
    child = w.run_dir('child')
    source = w.run_dir('source')
    relative = 'md_systems/MD_1'
    folder = source / relative
    w.atomic(child / 'config.json', {})
    w.atomic(child / 'run.json', {'config_sha256': w.digest(child / 'config.json')})
    w.atomic(folder / 'analysis/frames.json', {'frames': [1, 2]})
    w.atomic(folder / 'system.json', {'status': 'completed', 'compound_id': 'sample'})
    (folder / 'production.xtc').write_bytes(b'archived trajectory')
    (source / 'unrelated.txt').write_text('another system')
    files = {p.relative_to(source).as_posix(): w.digest(p) for p in folder.rglob('*') if p.is_file()}
    w.atomic(child / 'inherited_md.json', {'MD_1': {'system_id': 'MD_1', 'source_run': source.name, 'files': files}})
    return child, folder


def test_inherited_view_only_reads_the_selected_system_and_checks_its_files(projects):
    child, folder = projects
    assert studio.md_list(child.name)[0]['reused_from'] == 'source'
    w.atomic(folder / 'analysis/series.json', {'added_after_derivation': True})
    assert studio.md_data(child.name, 'MD_1')['series'] == {}
    assert studio.md_data(child.name, 'MD_1')['trajectory']['frames'] == [1, 2]
    assert studio.md_data(child.name, 'MD_other')['trajectory'] == {}
    w.atomic(folder / 'analysis/frames.json', {'frames': [3]})
    with pytest.raises(ValueError, match='artifact changed'):
        studio.md_data(child.name, 'MD_1')


@pytest.mark.parametrize('full', [False, True])
def test_export_preserves_only_frozen_members_and_allows_unrelated_workers(projects, full):
    child, folder = projects
    member = 'inherited/source/md_systems/MD_1/production.xtc'
    w._active[('unrelated', 'operation', 'worker')] = object()
    with w.acquire_compute('unrelated', lane='compute'):
        result = studio.export_run(child.name, {'full': full})
    filename = result['url'].split('/')[-1].split('?')[0]
    with zipfile.ZipFile(child / 'exports' / filename) as archive:
        manifest = json.loads(archive.read('EXPORT_MANIFEST.json'))
        assert manifest['inherited_sources']['MD_1'] == {'source_run': 'source', 'archive_prefix': member.rsplit('/', 1)[0]}
        assert all('unrelated.txt' not in name for name in archive.namelist())
        assert json.loads(archive.read(member.replace('production.xtc', 'analysis/frames.json')))['frames'] == [1, 2]
        digest = w.digest(folder / 'production.xtc')
        if full:
            assert hashlib.sha256(archive.read(member)).hexdigest() == manifest['files'][member] == digest
        else:
            assert member not in archive.namelist()
            assert manifest['omitted'] == [{'path': member, 'sha256': digest, 'bytes': len(b'archived trajectory')}]


@pytest.mark.parametrize('owner', ['child', 'source'])
@pytest.mark.parametrize('lane', ['compute', 'receptor', 'artifact-write', None])
def test_export_refuses_active_child_or_source(projects, owner, lane):
    child, _ = projects
    with w.acquire_compute(owner, lane=lane), pytest.raises(RuntimeError, match='active'):
        studio.export_run(child.name, {})


def test_handoff_publication_obeys_only_its_own_snapshot(projects, monkeypatch):
    from research import lifecycle
    child, _ = projects
    monkeypatch.setattr(lifecycle, '_handoff', lambda rid, reviews: {'published': rid})
    with w.acquire_compute(child.name, lane='snapshot'):
        with pytest.raises(RuntimeError, match='being exported'):
            lifecycle.handoff(child.name, {})
        assert lifecycle.handoff('unrelated', {}) == {'published': 'unrelated'}


@pytest.mark.parametrize('full', [False, True])
def test_changed_inherited_raw_file_never_publishes_archive(projects, full):
    child, folder = projects
    (folder / 'production.xtc').write_bytes(b'changed')
    with pytest.raises(ValueError, match='artifact changed'):
        studio.export_run(child.name, {'full': full})
    assert not list((child / 'exports').iterdir())


def test_inheritance_cannot_reference_another_system_file(projects):
    child, _ = projects
    inherited = w.read(child / 'inherited_md.json')
    inherited['MD_1']['files']['md_systems/MD_1/../../unrelated.txt'] = 'arbitrary'
    w.atomic(child / 'inherited_md.json', inherited)
    with pytest.raises(ValueError, match='Invalid inherited'):
        studio.export_run(child.name, {'full': True})
