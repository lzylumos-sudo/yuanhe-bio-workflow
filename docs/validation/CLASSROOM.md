# Public classroom workflow

On the Linux installation host, from a checkout with restored and patched
models and the workbench runtime, execute the following with a fresh path.
The host needs the CUDA-enabled OpenMM runtime, AmberTools and Vina.

```bash
bash deployment/run_classroom.sh /absolute/runtime-prefix /absolute/new-output
```

Open classroom.html locally. The offline page has no server dependency.
Each trace uses real saved frames after alignment, without interpolating
intermediate conformations. The gray reference is the starting pose. The
portable run records are provided separately from the source. To replay
analysis from a copied case without a model or GPU, use a fresh filename
with the following code from the repository root.

```bash
PYTHONPATH=deployment python -c 'from classroom_analyze import analyze; from pathlib import Path; import json,sys; print(json.dumps(analyze(Path(sys.argv[1])),allow_nan=False))' /absolute/dhfr/md01
```

## Evidence and limitations

The executed modules were run individually, using restored sources from
687fea7 and the preregistration at 73217c8. The wrapper was assembled
afterwards. See CLASS_DHFR_PROTOCOL.md and CLASS_DEMO_PLAN.md.
No ligand from a failed generation was replaced with a control.

- MurJ 9NU4 public pocket, Peptide2Mol seeds 17 and 29. One and eight
  valid structures respectively from 20 attempts each. This branch stops
  at generation and does not supply the 1DRF molecules.
- The separate 1DRF control reproduced top-1 poses within 2 angstroms for
  seeds 17, 41 and 97. The receptor preparation excludes hetero cofactors.
- The 1DRF scaffold case used REINVENT4 LibInvent on CPU. Twenty attempts
  produced 11 distinct structures. Nine passed the property screen and
  were docked. Eight passed the identity and pose filters. CLASS011 had
  the best retained Vina score (-11.712 kcal/mol). This is a prediction.
- AmberTools reported zero errors and eight warnings including initial
  hydrogen close contacts. The coordinates were energy minimized before
  100 ps equilibration. OpenMM CUDA produced two 1 ns explicit solvent
  trajectories with checkpoint reload at 500 ps for each. Each 10 ps
  solute frame includes the periodic box, step, temperature and potential
  energy. The frame and checkpoint hashes are in md01/checksums.json.
- Seeds 17 and 41 gave mean ligand RMSDs 2.289 and 1.139 angstroms
  respectively (sample SD 0.813), final 4.123 and 1.703 angstroms.
  Mean temperatures were 300.32 and 300.26 K. All saved frames had
  a protein contact within 4.5 angstroms. Substantial pose drift in one
  repeat limits interpretation. These are short engineering replicates.
  No activity, convergence or safety claim follows.
- The 92 measured development records in dev02 are a separate benchmark.
  They did not supply generated structures or MD inputs.

The two membrane cases and the one-time confirmation still require their
own prospective evidence. The class case cannot certify A1 through A5.
