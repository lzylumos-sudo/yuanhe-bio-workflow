# Development checkpoint | 0.11.0-dev.4

Scope: lzylumos-sudo/yuanhe-bio-workflow. Base bdb5503, preregistration 84404f0,
execution 43325ce, evidence 3a454ba and portable replay 936743f. No release or confirmation claim.

## Engineering

On WSL Linux with engineering pins, PDBFixer 1.12.0 and official Vina 1.2.7:
661 passed, 1 skipped (historical generated data absent), 2 warnings and 14 subtests passed.
The evidence UI backend subset separately passed 174 tests. Do not add overlapping counts.
Local checks do not certify remote Actions. See acceptance_A1.md through acceptance_A5.md.

    PYTHONPATH=00_workbench:02_docking/src:03_virtual_screening/src python -m pytest -o addopts= 00_workbench/tests deployment/tests 03_virtual_screening -q -rs
    python deployment/check_english.py
    python deployment/check_repository.py
    python deployment/check_governance.py
    python deployment/check_scientific_baseline.py
    python deployment/sync_platform_version.py --check

Set YUANHE_TOPOLOGY_TEST_PYTHON, YUANHE_BLIND_PROBE_VINA and PEPTIDE2MOL_TEST_SOURCE to
the verified interpreter, binary and patched sampling fixture. Use an isolated ZLIS_PYMOL_PYTHON.

## Activity evidence

One completed v0 development run, zero method revisions, no confirmation runs. See
[replay](dev_v0/README.md) and [preregistration](../../03_virtual_screening/benchmarks/PROTOCOL_CROSS_TARGET_V0.md).
A2A DEV has 10 stronger and 19 weaker parents across 8 Murcko groups. All 29 were scored.
Each method retrieved 1 hit in 3 positions, hit rate 0.3333, EF10 0.9667.

| Method | AP | ROC-AUC |
|---|---:|---:|
| Stock ZVSS | 0.50169 | 0.71579 |
| Vina | 0.48343 | 0.67895 |
| Vina per heavy atom | 0.35199 | 0.45263 |
| Crystal ECFP4 | 0.61739 | 0.77632 |

Paired AP change vs Vina +0.01826. Only 1295/2000 paired scaffold draws contained both
classes, below the required 1600. No valid 95% interval or superiority claim.
Primary list 0/29. Preliminary 0 hits in 2 vs Vina 1 in 2. Exploratory 1 in 1 vs Vina 0 in 1.
The 4EIY ligand had 9.699 A top-1 RMSD but 1.542 A at mode six.
Both false positives ranked 1 and 3 were tier B with best energy equal to representative
energy. See errors.csv for the nine missed actives. Geometry and protonation require independent
review before changing pose selection. No candidate qualification follows from these results.

## Admission and stopping rule

ChEMBL 37, exact binding Ki in nM. PDBe and API source hashes in dev_v0/sources.json.
CHEMBL210 screened 866 records. The only raw-count candidate CHEMBL3100637 retained
10 strong and 8 weak parents in 4 scaffolds after standardization and conflict removal.
It fails both the weak-class and scaffold minima. CHEMBL205 screened 11683 records.
CHEMBL5104289 retained 65/10 across 26 scaffolds and CHEMBL3269990 retained 20/12 across 8.
Both are confidence 9 direct human assignments, measured by substrate inhibition.
They require separate structural and endpoint review before scoring. No cross-target result.
No development substitution or threshold change was made. No new confirmation labels opened.
Next step is a prospectively registered replacement for the ineligible development target,
followed by full structural review, target-held-out evaluation and independent sealing.
The existing three A2A panels remain development-only. No v* or RC tag.

## Later evidence through the classroom run

The preceding historical checkpoint is superseded for development admission.
See [three development panels](dev02/README.md), [the frozen policy](../../03_virtual_screening/benchmarks/FROZEN_STOCK_VSTAR.md)
and [the classroom run](CLASSROOM.md). The development stop was met by
stock with no revisions. Confirmation support is untested. M2 3UON and
OPRM1 8EFO passed structural preparation only. HTR2C 8DPF and 8DPG
failed side-chain reconstruction checks at ILE75 and TRP120. M3 8EA0
and 8E9Z failed excess-bond checks. No labels were accessed. The public
repository had no independent review environment at inspection.
No release candidate was issued.

## Follow-up structural preflight

Under amendment 9bc8628 the native worker also accepted the structural
inputs for MT1 7VGY, A1 7LD3 and D1 7JVP. See confirmation_structure_review.json.
The first three provisional structures in order are 3UON, 8EFO and 7VGY.
These are not three admitted assay panels. Prior exposure, assay eligibility,
parent and series independence, and independent custody must be verified
before any confirmation run. No confirmation labels or predictions have
been accessed. The policy remains frozen.

The separate classroom case has 200 measured frames, trajectory summary
and evidence hashes in classroom_evidence.json. Local regression on
1b74a90 completed with 670 passed, one historical fixture skipped and
14 subtests passed. Desktop Edge exercised the eight-section report,
including both trajectories. Neither the demonstration nor these tests
close the remaining release gates.
