import json

import pytest

from zvss.custody import digest, verify_handoff


@pytest.mark.parametrize("fault", ["none", "hash", "duplicate", "labels", "extra", "policy", "row"])
def test_handoff(tmp_path, fault):
    panels = []
    for i in range(3):
        name = f"P{i:05d}"
        header = "blind_id,smiles" + (",active" if fault == "labels" else "")
        offset = 0 if fault == "duplicate" else 20*i
        rows = [f"{offset+j:032x},C" for j in range(20)]
        if fault == "row":
            rows[-1] += ",1"
        data = ("\n".join([header, *rows]) + "\n").encode()
        (tmp_path / (name + ".csv")).write_bytes(data)
        panels.append(dict(accession=name, sealed=digest(name.encode()),
                           admission="a"*64, inputs=digest(data)))
    raw = json.dumps(dict(policy="b"*64, development="c"*64, panels=panels)).encode()
    (tmp_path / "handoff.json").write_bytes(raw)
    if fault == "extra":
        (tmp_path / "truth.csv").touch()
    if fault == "hash":
        (tmp_path / "P00000.csv").write_bytes(b"changed")
    kwargs = dict(expected_manifest=digest(raw), development="c"*64,
                  frozen_policy=("e" if fault == "policy" else "b")*64)
    if fault == "none":
        assert len(verify_handoff(tmp_path, **kwargs)) == 3
    else:
        with pytest.raises(ValueError):
            verify_handoff(tmp_path, **kwargs)
