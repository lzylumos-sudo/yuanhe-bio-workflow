"""Optional co-crystal-guided ordering of Vina poses within a fixed candidate pool."""
from __future__ import annotations

import hashlib
from bisect import bisect_left, bisect_right
from pathlib import Path

from rdkit import Chem

from ..chem import rdio
from ..util import safe_float


POLICY = "crystal_consensus_v1"
TIER_OFFSET = {"A": 3, "B": 2, "C": 1}


def _midrank(value, ordered):
    return (bisect_left(ordered, value) + bisect_right(ordered, value)) / (2 * len(ordered))


def apply(ctx, entries, by_parent):
    """Both inputs are required. Missing terms and excluded geometries abstain."""
    strategy = ctx.config.get("scoring.activity_priority", "evidence")
    if strategy == "evidence":
        return None
    if strategy != POLICY:
        raise ValueError(f"Unknown scoring.activity_priority: {strategy}")
    if any(row.get("engine") != "vina" for row in entries):
        raise ValueError(f"{POLICY} requires Vina poses")
    path = Path(ctx.config.get("scoring.crystal_reference_sdf") or "")
    expected = ctx.config.get("scoring.crystal_reference_sha256")
    if not path.is_file() or not expected or hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError("A matching SHA-256 locked co-crystal ligand SDF is required")
    references = [mol for mol, _ in rdio.iter_sdf(str(path), strict=True)]
    if len(references) != 1 or references[0] is None or len(Chem.GetMolFrags(references[0])) != 1:
        raise ValueError("Expected one connected co-crystal ligand")
    reference = rdio.morgan_fingerprint(Chem.RemoveHs(references[0]))
    observations = []
    for row in entries:
        row["activity_priority_score"] = None
        row["crystal_consensus"] = None
        affinity = safe_float(row["raw"].get("affinity"))
        if row["tier"] not in TIER_OFFSET or affinity is None or row["flags"].get("excessive_strain"):
            continue
        pose = next(p for p in by_parent[row["compound_id"]] if p["pose_id"] == row["pose_id"])
        mol = rdio.mol_from_smiles(pose.get("canonical_smiles") or "")
        if mol is None or mol.GetNumHeavyAtoms() == 0 or len(Chem.GetMolFrags(mol)) != 1:
            continue
        similarity = rdio.morgan_similarity(reference, rdio.morgan_fingerprint(Chem.RemoveHs(mol)))
        observations.append((row, -affinity, similarity))
    affinities = sorted(a for _, a, _ in observations)
    similarities = sorted(s for _, _, s in observations)
    for row, affinity, similarity in observations:
        a = _midrank(affinity, affinities)
        s = _midrank(similarity, similarities)
        priority = (a + s) / 2
        row["crystal_consensus"] = {"tanimoto": similarity, "vina_percentile": a,
                                    "similarity_percentile": s, "within_tier_priority": priority}
        row["activity_priority_score"] = TIER_OFFSET[row["tier"]] + priority
    entries.sort(key=lambda e: (e["activity_priority_score"] is None,
                                -(e["activity_priority_score"] or 0), e["compound_id"]))
    for index, row in enumerate(entries, 1):
        row["rank"] = index
    return {"policy": POLICY, "eligible": len(observations), "reference_sha256": expected,
            "scope": "experimental activity ordering within this pool; prospective yield unknown"}
