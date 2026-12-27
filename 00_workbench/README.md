# Unified research workbench

The workbench is the single entry point for the integrated pipeline. It owns run creation, configuration freezing, stage state, review checkpoints, compute leases, logs, checkpoints and export. The scientific engines are invoked as isolated subprocesses.

## Start

```bash
python run_webui.py --no-browser
```

The default address is <http://127.0.0.1:8777/>. The service is unauthenticated and intended for loopback or a privately protected address. See `../DEPLOY.md` for the administrator installation.

## Code map

- `webui/workflow.py` — run state, configuration/input/source snapshots, stage start/cancel, shared compute lease and revision records.
- `webui/server.py` — standard-library HTTP API and static-file service.
- `webui/studio.py` / `studio_worker.py` — bounded preparation, receptor/box review, core selection, membrane preview and export operations.
- `webui/static/` — main HTML/JavaScript/CSS interface (`index.html`, `modules.html`, `licensing.html`).
- `pipeline_bridge.py` — real-stage adapters for preparation, generation, pre-docking review, Vina docking, ZVSS screening and MD.
- `research/` — budget, resource, lifecycle, identity, docking and MD queue helpers.
- `yuanhe/` — module/protocol registry, version identity and runtime resolution.
- `scientific/` — membrane construction, staged GROMACS, checkpoint recovery, ligand identity, target profile and validation helpers.
- `md_stage.py` — MD phase entry point used by the workbench worker.

The pre-docking feature lives in `research/` + `00_workbench/webui/static/js/predocking.js`; the scientific rules come from `02_docking/src/yuanhe_preflight` and `03_virtual_screening`.

## Tests

Run from this directory with the configured chemistry environment:

```bash
PYTHONPATH=. python -m pytest tests -q
```

The tests use synthetic fixtures where engines are unavailable. Real Vina, GROMACS and model checks are separate acceptance commands under `deployment/`.
