# Regression records

## Nonfinite pose ordering
Affected bdb5503. Selecting min by affinity on [NaN, -6] returned NaN instead of a rejected job.
Reproduce with python -c "print(min([float('nan'),-6]))".
834a613 rejects the whole invalid pose set without discarding unrelated jobs.
Run python -m pytest 00_workbench/tests/test_pose_scores.py with PYTHONPATH=00_workbench.

## Frozen bytes
At 3a454ba a fresh checkout normalized CSV line endings and replay rejected parents.csv.
Reproduce using the command in dev_v0/README.md on a fresh checkout.
936743f pins CSV bytes without changing recorded input digests. Fresh checkout replay matched
panels, macro estimates, bootstrap, decision and ranking SHA-256.

## Environment incidents
The initial non-CI environment lacked YAML in isolated subprocesses. The pinned environment passed.
Missing SBVS_PROJECT_ROOT prevented the first vendor installer run. Setting it before install
resolved this. PDBFixer 1.12.0 enabled explicit repair checks. The first browser fixture reused
an existing directory and a second launcher encountered a log lock. Isolated roots passed.
Missing PyMOL blocked module export until installed in a separate renderer environment.
Initial scoring omitted the native registration file and stopped before predictions.
The first admission script needed Chem.SanitizeMol after FragmentParent to initialize ring data.
None of these retries changed a scoring parameter.
