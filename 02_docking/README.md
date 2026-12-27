# Docking and pre-docking filters

This module provides the docking adapter and the pre-docking safety/availability rules used by the workbench.

- `src/sbvs2/` — official AutoDock Vina 1.2.7 protocol, receptor/ligand preparation, PDBQT/SDF mapping, box/seed handling and job records.
- `src/yuanhe_preflight/` — substructure-risk rules, SA/SCScore/retro-synthesis availability checks, gate and evidence contracts.
- `scripts/install_vendor.py` — downloads and verifies the recorded Vina executable for the target platform.
- `tests/v2/fixtures/` — the pinned 1DRF/folate reference pair (`1DRF.pdb`, `FOL_crystal.sdf`) and the prepared receptor/box under `tests/v2/fixtures/demo_1drf/` used by the reference control.
- `tests/v2/` — Vina/sbvs2 contracts; `tests/preflight/` — pre-docking rule and gate contracts.

```bash
PYTHONPATH=src python -m pytest tests/v2 tests/preflight -q
```

The module is used through the workbench and the independent docking module. `deployment/validate_reference_control.py` runs the real 1DRF/FOL reference docking check against the configured Vina executable using the fixture under `tests/v2/fixtures/`.

Vina affinity is a docking score, not an experimental affinity. Historical GNINA fields and scores are not mixed into the new Vina ranking.
