# Cross-target activity study v0 and bounded case matrix

Registered before new scoring or label access. This plan supersedes no historical verdict.
The A2A DEV, HOLDOUT1 and HOLDOUT2 series shipped together at 6799be7 and were updated at f546149.
Their isolation cannot be demonstrated. Treat all as development only and use DEV for the primary analysis.
No historical A2A series contributes to confirmation.

## Eligibility and gate

Development targets: human A2A (4EIY), beta-2 adrenergic receptor (2RH1), carbonic anhydrase II (3HS4).
Provisional confirmation targets: human M2 muscarinic receptor (3UON), delta opioid receptor (4N6H),
and PDE5A (1UDT). Verify structure, sequence, binding site and ligand identity first.
Exclude any confirmation target or series with prior exposure. Stop and amend prospectively if ineligible.
For new targets take direct human single-protein ChEMBL binding assays with confidence 9,
exact Ki in nM, no validity flags, independent experimental series, <=100 nM vs >=1000 nM.
Require at least 10 of each class and eight scaffold groups per target. Choose the largest eligible
single assay by unique parents, breaking ties by assay ID. Collapse salts to parent InChIKey,
discard contradictory measurements and remove confirmation parents with any development ECFP4
Tanimoto >=0.5 or identical nonempty Murcko scaffold. Apply the same exclusion between confirmation
targets in listed order. Use a separate blinded data custodian for admission, hashing and sealing.
Do not unseal before committing source snapshots, splits, v*, all predictions and hashes.
If these gates cannot be met report blocked. No substitute analysis may claim confirmation.

## Evaluation

Use stock ZVSS v0, native eligibility and frozen settings. Only scoring inputs are available to ranking.
Use best Vina energy, negative energy per heavy atom and achiral 2048-bit ECFP4 similarity to the
frozen crystallographic ligand as comparators. Retain failures at the tied bottom; no credit for
unfilled positions. Resolve budget ties by ascending blinded ID. Report hits, hit fraction, EF10
at ceil(N/10), threshold AP, midrank ROC-AUC and actual shortlist coverage and equal-size controls.
Equal target weights. Paired within-target Murcko cluster bootstrap, 2000 draws, seed 20261203,
percentile 95% intervals conditional on both classes, minimum 80% valid draws.

Leave one development target out at a time; use only remaining targets for selection. Target
mean EF10 > 1, mean paired AP gain > 0 and no EF10 loss vs Vina. Stop on success, two successive
non-improvements or five attempted revisions including failures. Require a new pre-run amendment
for each single target-independent change with mechanism, failure audit, prediction and parameters.
Freeze one policy before one confirmation. Claim enrichment only if mean EF10 and lower limit > 1.
Incremental value additionally requires mean paired AP gain and lower limit > 0 and no EF10 loss.
No retuning after confirmation. Report every failure and comparator.

## A2 case matrix

Before any full run lock reviewed structures, model hashes, reference values and tolerances.
MurJ and A2A require separate complete browser runs through export. Use two independent 1 ns
engineering replicas per case in a custom profile only, requiring finite energies, completion
and matching artifact hashes; report each trace and between-replica dispersion, no convergence claim.
Require native controls, tampered input rejection, zero-qualified abstention and interrupted
checkpoint restart without duplicate production steps. Missing inputs block the corresponding case.
