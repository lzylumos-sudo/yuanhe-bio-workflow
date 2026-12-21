# Development evidence only

Data credit: ChEMBL 37 (EMBL-EBI), assay CHEMBL4012872, Falsini et al. 2017, DOI 10.1021/acs.jmedchem.7b00457.
See [data licensing and attribution](../../../00_workbench/public_blind/LICENSE.md).
The source list covers the additional development admission screen and PDBe coordinates.
The frozen file identifies A2A inputs, worker, Git commit and Vina binary.
The first worker invocation lacked a registration file and stopped before scoring.
The second used a separate directory and an explicit registration bound to commit 43325ce.
No labels were given to the worker. The CLI manifest here changes only the relative
location of the existing DEV labels for portability. The original report embeds the run-time path.
The two reports therefore have different manifest hashes. Compare panels and macro results.

Run from the repository root on Linux with CI dependencies:

    PYTHONPATH=03_virtual_screening/src python -m zvss.blind_validation --manifest docs/validation/dev_v0/manifest.json --output /tmp/a2a-replay.json

Use an unused output name. The CSV ranking is written alongside the JSON.
The errors table covers all inactive parents in the first three and all active parents outside them.
The results measure retrospective affinity classification only.
