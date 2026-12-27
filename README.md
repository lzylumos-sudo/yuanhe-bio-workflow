# Yuanhe Bio Platform — course delivery

A runnable, UI-driven drug-discovery pipeline that starts from a peptide-bound receptor structure and moves through peptide-conditioned small-molecule generation, docking, evidence-based screening and an optional molecular-dynamics check.

The distinguishing part of this delivery is the **pre-docking design chain**: receptor/pocket preparation, Peptide2Mol sampling, core review, REINVENT4 expansion, substructure-risk review and pre-docking availability screening. Those stages can be skipped when an external molecule library is supplied.

## Pipeline

```
prepare -> peptide2mol -> core review -> reinvent4 -> risk -> availability
        -> Vina 1.2.7 docking -> ZVSS screening -> membrane/GROMACS MD (optional)
        -> reports and export
```

All stages write their own records. A run freezes its input, configuration and source snapshot; stages are started explicitly and can be resumed from their checkpoints. A completed process is not automatically a scientific validation.

## Repository layout

| Path | Purpose |
|---|---|
| `00_workbench/` | Workbench UI, run orchestration, review tools, pre-docking policy, membrane/GROMACS stage |
| `01_molecule_generation/` | Structure preparation and adapters for Peptide2Mol and REINVENT4 |
| `02_docking/` | AutoDock Vina 1.2.7 adapter (`sbvs2`) and pre-docking safety/availability rules (`yuanhe_preflight`) |
| `03_virtual_screening/` | ZVSS evidence screening and Y-MAVS membrane-aware analysis |
| `04_interaction_analysis/` | ZLIS static protein-ligand interaction analysis |
| `05_molecular_dynamics/` | Shared OpenMM parametrization, trajectory analysis and MM/PBSA helpers |
| `configs/` | Module registry, protocol registry and JSON schemas |
| `data/` | Reference structures and demo inputs |
| `deployment/` | Installation, environment locks, model pins and validation helpers |
| `<module>/tests/` | Each module keeps its own tests; the root `Makefile` runs them all |

## Quick start (Linux or WSL2)

1. Install the chemistry/web environment (Python 3.11+):

   ```bash
   python -m pip install -r deployment/validation_5090/pip-freeze.txt
   python -m pip install openmm==8.6.1 parmed==4.3.1 meeko==0.8.0 \
     biopython==1.85 openpyxl==3.1.5 cairosvg==2.7.1 lxml==5.4.0
   ```

2. Install the official Vina executable used by the docking adapter:

   ```bash
   python 02_docking/scripts/install_vendor.py vina
   ```

3. Start the workbench:

   ```bash
   python 00_workbench/run_webui.py --no-browser
   ```

   Open <http://127.0.0.1:8777/>. The service is unauthenticated and binds to loopback by design; do not expose it to an untrusted network.

4. In the UI, create a run, upload or select a receptor structure, review the receptor/box, and start the stages you need. `data/murj/500ns/` contains the four MurJ/9NU4 candidates with 500 ns MD stability packages (CMPC830, CMP102A, CMPB87, CMP3ADC); `data/structures/9nu4.pdb` is the receptor. The 1DRF/FOL pair is kept only as a public Vina reference-control fixture under `02_docking/tests/v2/fixtures/`, not as experiment data.

The production MD default is a research profile (500 ns, membrane system, GPU). For a course demo, the docking and screening stages run on CPU; MD can be run as a short, explicitly labelled demo trajectory once a CUDA/OpenMM/GROMACS environment is configured. See `DEPLOY.md` for the full installation and `05_molecular_dynamics/README.md` for the MD scope.

## Tests

```bash
make test
```

The target runs the workbench, generation, docking, screening, interaction-analysis and MD contract suites. GPU execution, model downloads and full 500 ns trajectories are outside this test command and are validated separately on the target host.

## Scientific boundaries

See [VALIDATION.md](VALIDATION.md) for the public redocking, cross-target and retrospective screening checks, including what is **not** supported.

- Docking score and screening qualification are not experimental affinity or activity.
- The repository does not contain wet-lab validation, and a short MD trajectory is not evidence of equilibrium convergence or binding free energy.
- Missing evidence is kept as missing; it is never converted into a pass.
- Model weights, generated environments and production trajectories are not committed. `DEPLOY.md` describes how to restore them.

## Not included in this delivery

The historical WEDGE analysis pages (`pepwedge`), the public A2A retrospective benchmark (including its UI, labels and scorer), the legacy `sbvs` CLI, the standalone OpenMM workflow, the public React demo site, the old release/deployment history and the research-governance audit documents were removed from this course delivery. They remain in the research repository's git history. This delivery keeps only the pipeline, its UI and the tests needed to run and verify it.

## License

The original project contributions use the PolyForm Noncommercial License 1.0.0; third-party components keep their own terms. See `LICENSE`, `LICENSE_SCOPE.txt` and `THIRD_PARTY_NOTICES.md`.
