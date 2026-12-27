# DEKOIS 2.0 validation workspace

This directory records the cross-target evaluation of ZVSS against Vina on DEKOIS 2.0. It is a **negative / inconclusive** result: the original ZVSS ranking did not consistently beat Vina, and the improved v2 (crystal-ligand contact fingerprint + Vina rank aggregation) did not achieve a statistically significant AP gain on the 20-target holdout.

## Files

- `PROTOCOL.md` — frozen pre-registration (v1.4).
- `DEV_RESULTS.md` — dev diagnosis, including failed improvement attempts and the v2 candidate.
- `HOLDOUT_RESULTS.md` — holdout progress/table.
- `results/` — per-target `*_eval_v2.json`, `holdout_v2_aggregate.json`, original-ZVSS holdout evals, and the qualification analysis (`*_qual_eval.json`, `holdout_qual_aggregate.json`).
- `scripts/` — docking, target-region generation, crystal redocking QC, reference-contact Jaccard, v2 evaluation, aggregation.
- The final narrative and limitations are in the repository root `VALIDATION.md` §8 (ranking) and §9 (Tier A qualification/filtering).

## Data

- DEKOIS 2.0, 81 targets. Source used: HuggingFace `THU-ATOM/dekois_airdd` (`dekois_airdd.zip`), received 2025-12-15.
- 40 unique actives and about 1176 unique decoys per target; fixed 400-decoy subsample (seed derived from target name and `20261225`).
- Receptor/box: DEKOIS `receptor.pdb` and crystal `ligand.sdf`; Vina 1.2.7 binary.

## Environment

The run used `/home/star/yuanhe_validate` on `ubuntu-research` (10.194.53.196):
- Python venv built from `/home/star/sbvs_platform/env` with `rdkit`, `meeko`, `MDAnalysis`, `prolif`, `posebusters`, `scikit-learn`.
- Official Vina 1.2.7 at `/home/star/yuanhe_validate/vina`.
- Meeko helper `mk_prepare_receptor.py` on `PATH`.
- Scripts contain this absolute workspace path; edit `BASE`/`ROOT` if reproducing elsewhere.

## Key commands (from the remote workspace)

```bash
# target mapping / pocket region generation (see scripts and PROTOCOL.md)
./venv/bin/python make_regions.py

# crystal-ligand redocking QC
PATH=$HOME/sbvs_platform/env/bin:$PATH ./venv/bin/python redock_crystal.py dhfr

# docking
PATH=$HOME/sbvs_platform/env/bin:$PATH ./venv/bin/python run_docking2.py \
  --target dhfr --bench dekois_meta/dhfr --out dev_dock/dhfr --n-decoys 400 --workers 80

# top-1 pose input + v2 evaluation
./venv/bin/python prepare_dev_input.py --target dhfr --dock dev_dock/dhfr \
  --bench dekois_meta/dhfr --out dev_inputs/dhfr --n-decoys 400
./venv/bin/python v2_eval.py --target dhfr --input dev_inputs/dhfr/input \
  --selected dev_inputs/dhfr/selected.csv --bench dekois_meta/dhfr \
  --out dev_inputs/dhfr/eval_v2.json
```

## Scientific boundary

- Docking score and contact similarity are not affinity or activity.
- The DEKOIS 2.0 `airdd` mirror shows active/decoy protonation and property mismatch; ligand-property features (formal charge, logP, TPSA, HBA, rotatable bonds, heavy atoms, MW) were explicitly excluded to avoid exploiting that bias.
- The v2 result is not statistically significant (AP Δ = +0.00495, 95% CI [−0.0262, +0.0393], p = 0.956). Do not describe it as “ZVSS beats Vina”.


## Tier A qualification analysis

`PRE_REGISTRATION_QUALIFICATION_v1.md` defines the pre-registered secondary endpoint:

- Tier A precision/recall vs prior;
- false positives at fixed recall R=0.8 (primary), 0.9, 0.95;
- top-k precision/recall at k=20 and top 10%.

Result: **negative**. Tier A precision 0.0858 vs prior 0.0863; R=0.8 ΔFP = −1.58, 95% CI [−25.67, +25.67]; only 12/17 targets could reach R=0.8. Three of 20 holdout targets (`cyp2a6`, `parp-1`, `pi3kg`) crashed in the strain stage (RDKit MMFF `Invariant Violation`), so the qualification analysis covers 17/20. The original ZVSS Tier A layer is not an active-enriching filter on this benchmark.
