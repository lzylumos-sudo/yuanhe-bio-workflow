"""Verify a blinded three-panel handoff without opening any label file."""
import csv
import hashlib
import io
import json
import re
from pathlib import Path


def digest(data):
    return hashlib.sha256(data).hexdigest()


def verify_handoff(root, *, expected_manifest, frozen_policy, development):
    """Trust anchors must come from previously recorded external commitments."""
    root = Path(root)
    raw = (root / "handoff.json").read_bytes()
    if digest(raw) != expected_manifest:
        raise ValueError("Handoff changed")
    doc = json.loads(raw)
    if set(doc) != {"policy", "development", "panels"}:
        raise ValueError("Unexpected handoff fields")
    for key, expected in [("policy", frozen_policy), ("development", development)]:
        if doc[key] != expected or not re.fullmatch("[a-f0-9]{64}", expected):
            raise ValueError("Mismatched commitment")
    panels = doc["panels"]
    if len(panels) != 3:
        raise ValueError("Exactly three independent panels required")
    names, labels, ids = set(), set(), set()
    for panel in panels:
        if set(panel) != {"accession", "inputs", "sealed", "admission"}:
            raise ValueError("Unexpected panel fields")
        name = panel["accession"]
        if not re.fullmatch("[A-Z0-9]{6,10}", name) or name in names:
            raise ValueError("Invalid or repeated accession")
        names.add(name)
        for field in ("inputs", "sealed", "admission"):
            if not re.fullmatch("[a-f0-9]{64}", panel[field]):
                raise ValueError("Invalid commitment")
        if panel["sealed"] in labels:
            raise ValueError("Repeated sealed commitment")
        labels.add(panel["sealed"])
        path = root / (name + ".csv")
        if path.is_symlink() or not path.is_file():
            raise ValueError("Invalid panel file")
        data = path.read_bytes()
        if digest(data) != panel["inputs"]:
            raise ValueError("Panel changed")
        reader = csv.reader(io.StringIO(data.decode("utf-8")), strict=True)
        if next(reader, []) != ["blind_id", "smiles"]:
            raise ValueError("Unexpected scoring fields")
        size = 0
        for row in reader:
            if len(row) != 2 or not row[1] or any(c.isspace() for c in row[1]):
                raise ValueError("Invalid scoring row")
            if row[0] in ids or not re.fullmatch("[0-9a-f]{32}", row[0]):
                raise ValueError("Invalid or repeated blind ID")
            ids.add(row[0])
            size += 1
        if size < 20:
            raise ValueError("Insufficient parents")
    if {p.name for p in root.iterdir()} != {"handoff.json"} | {n + ".csv" for n in names}:
        raise ValueError("Unexpected handoff files")
    return sorted(names)
