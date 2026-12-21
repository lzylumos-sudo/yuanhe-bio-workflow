# Development results for the frozen stock method

Data from ChEMBL 37, EMBL-EBI. See [attribution and terms](../../../00_workbench/public_blind/LICENSE.md),
[admission](../../../03_virtual_screening/benchmarks/PROTOCOL_DEV_V0_RUN_02.md)
and [A2A source](../dev_v0/README.md). Only previously exposed development
endpoints are included. No confirmation results.

| Panel | Strong / total | EF10 stock / Vina | AP stock / Vina | Top-1 RMSD (A) |
|---|---:|---:|---:|---:|
| A2A |10/29|0.967 / 0.967|0.50169 / 0.48343|9.70|
| DRD3 |20/40|1.500 / 1.500|0.64715 / 0.67606|0.968|
| DRD2 |13/23|1.179 / 0.590|0.68240 / 0.64247|1.209|

The same Vina binary, protocol and worker were used. A2A was previously
run at 43325ce with RDKit 2024.09.6. The new executions at 1e119c5 used
2026.03.1 and fixed author-chain lookup. RDKit version is a possible
confounder. DRD3 and DRD2 are related receptors. A2A failed top-1 pose
recovery. Do not infer generalization or convergence.

The only eligible policy was stock. No training or hyperparameter search
took place. Withholding A2A, DRD3 and DRD2 in turn, the other two targets'
mean EF10 and paired AP differences were (1.33974, +0.00551),
(1.07308, +0.02909) and (1.23333, -0.00533). The last training pair
missed the AP target. Pooled held-out means met the registered development
stop with EF10 1.21538 vs 1.01880 and AP +0.00976. Zero revision attempts.
No intervals because 1289/2000 valid draws fall below 1600.
All comparators and paired differences are in audited.json. The historical
eval.json conflated development stopping with interval-based confirmation.
The correction changes only decision metadata and evaluator digest.
To replay from this folder with the screening src directory on PYTHONPATH,
run python -m zvss.blind_validation --manifest manifest.json --output replay.json.

audit.csv links every parent to its representative pose metrics. At the
top-decile budget all 4 false positives and 37 missed strong binders passed
representative pose QA. The false positives were larger on average within
each panel (27.5 vs 25.44, 24 vs 19.18, 34 vs 30.82 heavy atoms). Their
stored strain scores span 9.69 to 40.31. All 41 input structures had zero
net formal charge. This does not establish correct protonation. All four
false positives were classified membrane embedded. No receptor ensemble
was used. These observations cannot distinguish size bias from binding
mode or protonation effects. Independent future studies could test size
normalization. No such modification was applied here.

There were 83 abstentions, six preliminary and three exploratory roles,
zero primary. The screening stage named md did not execute production MD.
