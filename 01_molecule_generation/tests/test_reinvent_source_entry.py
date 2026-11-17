"""Source-origin isolation regression using fake modules, never loading model weights."""
import importlib.util
import json
import subprocess
import sys
from pathlib import Path
import pytest

ENTRY=Path(__file__).resolve().parents[1]/'src/adapters/reinvent_source_entry.py'

def make_tree(root):
    (root/'reinvent').mkdir(parents=True)
    (root/'reinvent/__init__.py').write_text('')
    (root/'reinvent_plugins/components').mkdir(parents=True)
    (root/'reinvent_plugins/components/example.py').write_text('VALUE = 7\n')
    (root/'reinvent/Reinvent.py').write_text('from reinvent_plugins.components.example import VALUE\ndef main_script():\n assert VALUE == 7\n return 0\n')

def test_selected_tree_with_namespace_plugins(tmp_path):
    source=tmp_path/'selected';make_tree(source);audit=tmp_path/'audit.json'
    result=subprocess.run([sys.executable,'-I',str(ENTRY),'--source',str(source),'--audit',str(audit),'--','--seed','0'],capture_output=True,text=True)
    assert result.returncode==0,result.stderr
    rows=json.loads(audit.read_text())['imports']
    assert 'reinvent_plugins.components.example' in rows
    assert all(Path(p).is_relative_to(source) for p in rows.values())

def test_missing_selected_module_does_not_fall_through(tmp_path):
    source=tmp_path/'selected';make_tree(source)
    (source/'reinvent_plugins/components/example.py').unlink()
    audit=tmp_path/'audit.json'
    result=subprocess.run([sys.executable,'-I',str(ENTRY),'--source',str(source),'--audit',str(audit)],capture_output=True,text=True)
    assert result.returncode!=0 and 'Module missing from selected' in result.stderr

def test_module_symlink_escape_is_rejected(tmp_path):
    source=tmp_path/'selected';make_tree(source)
    external=tmp_path/'external.py';external.write_text("raise AssertionError('must not execute')\n")
    module=source/'reinvent_plugins/components/example.py';module.unlink()
    module.symlink_to(external)
    result=subprocess.run([sys.executable,'-I',str(ENTRY),'--source',str(source),'--audit',str(tmp_path/'audit.json')],capture_output=True,text=True)
    assert result.returncode!=0 and 'outside selected source' in result.stderr
