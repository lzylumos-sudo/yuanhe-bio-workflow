# Molecular dynamics modules

This directory supplies the shared scientific libraries used by the workbench's membrane/GROMACS route and by the independent MD module:

- `modules/parameterization/` — HF/6-31G* ESP + two-stage RESP charges, GAFF2 assignment and AmberTools/Psi4 helpers.
- `modules/md/` — OpenMM system building and short/standalone MD primitives.
- `modules/analysis/` — trajectory analysis, RMSD/RMSF, contacts and MM/PBSA helpers.
- `modules/utils/` — chemistry, file and configuration helpers.

`config/default.yaml` holds the research MD defaults (500 ns production, 1 ns transaction segments, 10 ps output, 100 ps checkpoints). `config/smoke.yaml` is an explicitly shorter engineering profile. The workbench's explicit-membrane GROMACS path is separate from ordinary aqueous OpenMM and is configured through `00_workbench/scientific/membrane.py`.

The standalone OpenMM command-line workflow (`modules/automation`, `scripts/`, `examples/`, `run.sh`) was removed from this delivery. The shared libraries remain because the workbench imports them.

```bash
python -m pytest tests -q
```

A short trajectory is not evidence of equilibrium convergence or binding free energy. The 500 ns research protocol and formal final-window analysis require a configured GPU environment and target-host acceptance.
