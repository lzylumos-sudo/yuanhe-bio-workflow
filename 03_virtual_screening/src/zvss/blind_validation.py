"""Evaluate hash-locked, label-blind predictions against public measured endpoints.

Use python -m zvss.blind_validation --manifest locks.json --output result.json.
One panel is one assay library. The manifest names scores, labels and the
pre-reveal SHA-256 of each. CSVs must contain exactly the same blinded IDs.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import hypergeom


def _rows(path, expected_digest):
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected_digest:
        raise ValueError(f"Frozen input SHA-256 mismatch: {path.name}")
    with path.open(encoding="utf-8-sig", newline="") as stream:
        records = list(csv.DictReader(stream))
    keyed = {r["blind_id"]: r for r in records}
    if not keyed or "" in keyed or len(keyed) != len(records):
        raise ValueError(f"Missing or duplicate blind ID: {path.name}")
    return keyed


def _number(value):
    if value in ("", None):
        return None
    x = float(value)
    if not math.isfinite(x):
        raise ValueError("Non-finite score: record a failure as an empty cell")
    return x


def _docking_scores(row):
    affinity = _number(row["vina_best"])
    atoms = _number(row["heavy_atoms"])
    evidence = _number(row["zvss_evidence"])
    tier = row["zvss_tier"]
    if evidence is not None and tier not in {"A", "B", "C", "D"}:
        raise ValueError("Evidence score without a valid ZVSS tier")
    return {
        "vina": None if affinity is None else (-affinity,),
        "vina_efficiency": None if affinity is None or not atoms or atoms <= 0 else (-affinity / atoms,),
        "reference_similarity": None if not row.get("reference_similarity") else (_number(row["reference_similarity"]),),
        "zvss": None if evidence is None else (-ord(tier), evidence),
    }


class Ranking:
    """Stable blinded-ID cutoff order and tie groups for threshold-based AP/AUC."""

    def __init__(self, ids, scores):
        self.coverage = sum(s is not None for s in scores)
        self.order = np.array(sorted(range(len(ids)), key=lambda i: ids[i]))
        self.order = np.array(sorted(self.order, key=lambda i: (scores[i] is not None, scores[i]), reverse=True))
        ordered = [scores[i] for i in self.order]
        self.scored = np.array([s is not None for s in ordered], dtype=bool)
        self.groups = np.array([0] + [i for i in range(1, len(ids)) if ordered[i] != ordered[i-1]])

    def metrics(self, y, weights):
        w = weights[self.order]
        positives = y[self.order] * w
        n = int(w.sum())
        active = int(positives.sum())
        if not 0 < active < n:
            raise ValueError("Activity evaluation needs both measured classes")
        k = math.ceil(n / 10)
        retained = np.clip(k - (np.cumsum(w) - w), 0, w)
        hits = int((retained * y[self.order] * self.scored).sum())
        group_n = np.add.reduceat(w, self.groups)
        group_p = np.add.reduceat(positives, self.groups)
        present = group_n > 0
        group_n, group_p = group_n[present], group_p[present]
        cumul_p = np.cumsum(group_p)
        ap = float((group_p * cumul_p / np.cumsum(group_n)).sum() / active)
        group_neg = group_n - group_p
        lower_neg = n - active - np.cumsum(group_neg)
        auc = float((group_p * (lower_neg + 0.5 * group_neg)).sum() / (active * (n - active)))
        return dict(k=k, hits=hits, unscored_in_top=int(retained[~self.scored].sum()),
                    hit_rate=hits/k, ef10=hits*n/(k*active), ap=ap, roc_auc=auc)


def _panel(root, spec):
    preds = _rows(root / spec["scores"], spec["scores_sha256"])
    truth = _rows(root / spec["labels"], spec["labels_sha256"])
    if preds.keys() != truth.keys():
        raise ValueError("Score and label identities differ; retain failures in the frozen pool")
    ids = sorted(truth)
    # Legacy panels already contain one row per parent. New panels provide
    # hashed score-side identities; choose the lowest blind ID before scoring.
    original_n = len(ids)
    if spec.get("require_parent") or any("parent_inchikey" in preds[i] for i in ids):
        import re
        parents = {}
        for i in ids:
            key = preds[i].get("parent_inchikey", "")
            if not re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]", key):
                raise ValueError("Invalid parent InChIKey")
            first = parents.setdefault(key, i)
            if any(truth[i][field] != truth[first][field] for field in ("active", "scaffold")):
                raise ValueError("Conflicting parent observations")
        ids = list(parents.values())
    if any(truth[i]["active"] not in {"0", "1"} or not truth[i]["scaffold"] for i in ids):
        raise ValueError("Every parent requires a binary measured label and a scaffold group")
    y = np.array([int(truth[i]["active"]) for i in ids], dtype=int)
    groups, group_ix = np.unique([truth[i]["scaffold"] for i in ids], return_inverse=True)
    per_parent = [_docking_scores(preds[i]) for i in ids]
    if spec.get("revision_column"):
        for i, row in zip(ids, per_parent):
            score = _number(preds[i][spec["revision_column"]])
            row["revision"] = None if score is None else (score,)
    ranks = {name: Ranking(ids, [row[name] for row in per_parent]) for name in per_parent[0]}
    unit = np.ones(len(ids), dtype=int)
    base = {}
    for name, rank in ranks.items():
        if name == "reference_similarity" and rank.coverage == 0:
            continue
        m = rank.metrics(y, unit)
        budget_order = rank.order[:m["k"]]
        scored_at_cutoff = rank.scored[:m["k"]]
        m.update(ranking=[ids[j] for j in rank.order], scored=rank.coverage, unscored=len(ids)-rank.coverage,
                 top_ids=[ids[j] for j in budget_order[scored_at_cutoff]],
                 unfilled_budget=m["k"] - int(scored_at_cutoff.sum()),
                 random_tail=float(hypergeom.sf(m["hits"]-1, len(ids), int(y.sum()), m["k"])),
                 random_tail_at_selected_size=float(hypergeom.sf(m["hits"]-1, len(ids), int(y.sum()),
                                                                  int(scored_at_cutoff.sum()))))
        base[name] = m
    actual = {}
    for role in ("primary", "preliminary", "exploratory"):
        chosen = [i for i in ids if preds[i].get("selection_role") == role]
        h = sum(int(truth[i]["active"]) for i in chosen)
        v = ranks["vina"].order[:len(chosen)]
        actual[role] = dict(selected=len(chosen), hits=h, ids=chosen,
                            hit_rate=h/len(chosen) if chosen else None,
                            vina_hits_at_same_size=int((y[v] * ranks["vina"].scored[:len(v)]).sum()))
    selected_ids = sorted({bid for ranking in base.values() for bid in ranking["top_ids"]}
                          | {bid for role in actual.values() for bid in role["ids"]})
    public_fields = ("active", "chembl_id", "assay_id", "doi", "standard_type", "standard_relation",
                     "standard_value", "standard_units", "measurements")
    result = dict(name=spec["name"], duplicates=original_n-len(ids), n=len(ids), actives=int(y.sum()), prevalence=float(y.mean()),
                  scaffold_groups=len(groups), methods=base, native_shortlists=actual,
                  shortlisted_measurements={i: {k: truth[i][k] for k in public_fields if k in truth[i]}
                                            for i in selected_ids})
    return result, (y, group_ix, len(groups), {k:ranks[k] for k in base})


def _decision(method, vina, usable, phase, name):
    enrichment = bool(usable and method["ef10"] > 1 and method["ef10_ci95"][0] > 1)
    increment = bool(enrichment and method["delta_ap_vs_vina"] > 0
                     and method["delta_ap_vs_vina_ci95"][0] > 0 and method["ef10"] >= vina["ef10"])
    verdict = {"phase": phase, "method": name, "enrichment_supported": enrichment,
               "increment_over_vina_supported": increment}
    if phase == "development":
        # The preregistered development stop uses point estimates only.
        # Confirmation support above still requires both confidence bounds.
        stop = bool(method["ef10"] > 1 and method["ef10"] >= vina["ef10"]
                    and method["delta_ap_vs_vina"] > 0)
        verdict["development_target_met"] = stop
        verdict["use_revision_for_confirmation"] = not stop
    return verdict


def evaluate(root, manifest, *, samples=2000, seed=20261203):
    if not manifest["panels"] or samples < 100:
        raise ValueError("At least one panel and 100 bootstrap draws are required")
    panels, inputs = zip(*[_panel(root, p) for p in manifest["panels"]])
    if len({p["name"] for p in panels}) != len(panels):
        raise ValueError("Panel names must be unique")
    revisions = {p.get("revision_column") for p in manifest["panels"]}
    if len(revisions) != 1:
        raise ValueError("All panels must use the same preregistered ranking policy")
    methods = set.intersection(*(set(p["methods"]) for p in panels))
    result = {"schema":"yuanhe.blind-activity/1", "panels":list(panels), "macro":{},
              "bootstrap":{"unit":"scaffold within assay; equal assay weights", "requested":samples, "seed":seed}}
    # The shared within-panel resample is paired across all methods.
    rng = np.random.default_rng(seed)
    draws = {name: [] for name in methods}
    for _ in range(samples):
        per_method = {name: [] for name in methods}
        for y, group_ix, n_groups, ranks in inputs:
            multiples = np.bincount(rng.integers(0,n_groups,size=n_groups),minlength=n_groups)
            w = multiples[group_ix]
            if not 0 < int(y @ w) < int(w.sum()):
                break
            for name in methods:
                m = ranks[name].metrics(y,w)
                per_method[name].append([m["ef10"],m["ap"],m["roc_auc"],m["hit_rate"]])
        else:
            for name in methods:
                draws[name].append(np.mean(per_method[name],axis=0))
    valid = len(draws["vina"])
    usable = all(p["scaffold_groups"] >= 8 for p in panels) and valid >= 0.8*samples
    result["bootstrap"].update(valid=valid, intervals_available=usable)
    def interval(values):
        return np.quantile(values,[0.025,0.975]).tolist() if usable else None
    for name in sorted(methods):
        means = {k:float(np.mean([p["methods"][name][k] for p in panels])) for k in ("ef10","ap","roc_auc")}
        means["delta_ap_vs_vina"] = means["ap"]-float(np.mean([p["methods"]["vina"]["ap"] for p in panels]))
        means["ef10_ci95"] = means["delta_ap_vs_vina_ci95"] = None
        if usable:
            x = np.asarray(draws[name])
            means["ef10_ci95"] = interval(x[:,0])
            means["delta_ap_vs_vina_ci95"] = interval(x[:,1] - np.asarray(draws["vina"])[:,1])
        means["paired"] = {}
        for col, metric in enumerate(("ef10", "ap", "roc_auc", "hit_rate")):
            value = float(np.mean([p["methods"][name][metric] for p in panels]))
            means[metric] = value
            means[metric+"_ci95"] = interval(x[:,col]) if usable else None
            for comparator in sorted(methods - {name}):
                baseline = float(np.mean([p["methods"][comparator][metric] for p in panels]))
                means["paired"].setdefault(comparator, {})[metric] = {
                    "delta": value - baseline,
                    "ci95": interval(x[:,col] - np.asarray(draws[comparator])[:,col]) if usable else None}
        result["macro"][name] = means
    phase = manifest.get("phase", "unspecified")
    decision_method = "revision" if next(iter(revisions)) else "zvss"
    result["decision"] = _decision(result["macro"][decision_method], result["macro"]["vina"],
                                   usable, phase, decision_method)
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args(argv)
    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
    from . import CODE_VERSION
    table = args.output.with_suffix(".ranks.csv")
    if args.output.exists() or table.exists() or table == args.output:
        raise FileExistsError("Choose a new JSON and ranking table destination")
    result = evaluate(args.manifest.resolve().parent, manifest,
                      samples=manifest.get("samples", 2000), seed=manifest.get("seed", 20261203))
    result["versions"] = {"zvss_evaluator": CODE_VERSION,
                          "vina": manifest.get("vina_version", "unverified"),
                          "zvss_scoring": manifest.get("zvss_version", "unverified")}
    with table.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["panel","method","rank","blind_id","scored"])
        for panel in result["panels"]:
            for method, values in sorted(panel["methods"].items()):
                for rank, bid in enumerate(values["ranking"], 1):
                    writer.writerow([panel["name"],method,rank,bid,int(rank <= values["scored"])])
    result["ranking_sha256"] = hashlib.sha256(table.read_bytes()).hexdigest()
    result["input_locks"] = manifest
    result["manifest_sha256"] = hashlib.sha256(args.manifest.read_bytes()).hexdigest()
    result["evaluator_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    with args.output.open("x",encoding="utf-8") as stream:
        json.dump(result,stream,indent=2,allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
