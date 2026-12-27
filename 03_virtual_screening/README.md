# Yuanhe Screening (ZVSS)

Evidence-led candidate prioritization for structure-based drug discovery. The module turns Vina poses and target evidence into reviewable decisions: what passed, what failed, what remains unknown, and what should receive the next calculation or experiment.

## What the decision layer does

| Question | Implementation | Boundary |
|---|---|---|
| Is the pose usable? | Pose QA and evidence tiers | High affinity cannot replace QA |
| Does it occupy the intended region? | Target-region contacts and mechanism evidence | Contact is geometric evidence, not demonstrated inhibition |
| Is the docking result repeatable? | Seed-based redocking and qualification | Repeats of one engine are not independent affinity measurements |
| Is the conformation strained? | Strain assessment | Warning and blocking failure remain distinct |
| Is the membrane context supported? | Orientation evidence / proxy status | A geometric proxy is not membrane biology |
| Which candidates deserve follow-up? | Qualification, evidence score and diversity | Formal, preliminary and exploratory lists remain separate |

`select/qualify.py` defines formal qualification; `select/pipeline.py` allocates candidates and records exclusions; `scoring/aggregate.py` combines evidence and chooses representative poses; `report/render.py` produces reviewable outputs.

## Y-MAVS

Targets with `screening_mode: membrane_aware` run the membrane-aware analysis: membrane regions, ligand-defined pocket analysis, static geometric accessibility, compatibility descriptors, optional multi-state evidence and evidence-first ranking. See `docs/YMAVS.md` and `configs/targets/membrane_protein_template.yaml`.

## Entry points

```bash
python -m pip install -e .
zvss --root . doctor --with-tools
zvss --root . run --input /path/to/vina/results --target configs/targets/ecmurj.yaml --budget configs/budgets/quick.yaml
zvss --root . serve --port 8770
```

The integrated pipeline runs the same engine through `00_workbench/pipeline_bridge.py`. The standalone web view is read-only; do not run a new job against an active or historical run directory.

```bash
PYTHONPATH=src python -m pytest tests -q
```

Dependencies and their license/installation notes are in `docs/DEPENDENCIES.md`. Missing optional dependencies produce explicit blocked/unsupported states, never passes. Model training, calibrated ADMET prediction and a validated active-learning loop are outside this module's demonstrated scope.
