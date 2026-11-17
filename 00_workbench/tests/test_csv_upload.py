import hashlib
from pathlib import Path
import sys
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from webui import studio,workflow
from research.qualification import external_rows

def test_csv_upload_keeps_bytes_and_is_consumable(tmp_path,monkeypatch):
    monkeypatch.setattr(workflow,'ROOT',tmp_path)
    text='\ufeffsmiles,name\r\nCCO,"ethanol, control"\r\n'
    result=studio.upload({'kind':'candidates','name':'../../control.csv','text':text})
    source=tmp_path/result['imported_candidates']
    assert source.parent==tmp_path/'inputs'
    assert source.read_bytes()==text.encode('utf-8')
    assert result['sha256']==hashlib.sha256(text.encode('utf-8')).hexdigest()
    assert result['rows']==1 and result['chemistry_validated'] is False
    rows=list(external_rows(tmp_path,result['imported_candidates'],10))
    assert rows[0]['smiles']=='CCO' and rows[0]['name']=='ethanol, control'
    second=studio.upload({'kind':'candidates','name':'control.csv','text':'smiles\nCCN\n'})
    assert second['imported_candidates']!=result['imported_candidates']
    assert source.read_bytes()==text.encode('utf-8')

@pytest.mark.parametrize('name,text',[
    ('m.py','smiles\nCCO\n'),('m.csv','SMILES\nCCO\n'),
    ('m.csv','smiles,smiles\nCCO,CCN\n'),('m.csv','smiles\n'),
    ('m.csv','smiles,name\n,empty\n'),('m.csv','smiles,name\nCCO\n'),
    ('m.csv','smiles\nCCO,extra\n'),('m.csv','smiles\n"unterminated\n'),
])
def test_invalid_csv_never_writes_input(tmp_path,monkeypatch,name,text):
    monkeypatch.setattr(workflow,'ROOT',tmp_path)
    with pytest.raises(ValueError):studio.upload({'kind':'candidates','name':name,'text':text})
    assert not (tmp_path/'inputs').exists()

def test_unknown_kind_and_oversize_rejected(tmp_path,monkeypatch):
    monkeypatch.setattr(workflow,'ROOT',tmp_path)
    for payload in [{'kind':'unknown','name':'m.csv','text':'smiles\nCCO\n'},
                    {'kind':'candidates','name':'m.csv','text':'x'*(8*1024*1024+1)}]:
        with pytest.raises(ValueError):studio.upload(payload)
    assert not (tmp_path/'inputs').exists()
