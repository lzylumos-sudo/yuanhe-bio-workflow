# Workbench web interface

The main page is `static/index.html`, driven by `static/js/studio.js` and `studio-tools.js`. It connects run management, receptor/box review, core selection, pre-docking review, screening budgets, membrane construction, MD recovery, analysis and export.

`static/modules.html` + `static/js/module-jobs.js` expose the independent module launcher. `static/licensing.html` carries the license scope.

## Server

`server.py` uses only the Python standard library for HTTP transport. It binds to `127.0.0.1` by default, validates Host/Origin headers, limits body sizes, confines artifact paths and uses explicit compute leases. It is **not** a multi-user authentication system.

Start it from `00_workbench/`:

```bash
python run_webui.py --no-browser
```

Scientific tasks and RDKit drawing require the configured service interpreter; the launcher checks RDKit/NumPy/drawing dependencies before serving.

## API surface

| Area | Endpoints |
|---|---|
| Project/run | `GET /api/project`, `POST /api/project/runs`, `GET /api/project/run/<id>`, stage start/cancel/review/rows/log/pose/structure, pre-docking review |
| Studio tools | `POST /api/studio/upload|environment|diagnostics`, `GET|POST /api/studio/run/<id>/<action>` |
| Independent modules | `GET|POST /api/modules/jobs`, `GET /api/modules/jobs/<id>`, start/cancel |
| Governance | `GET /api/v1/versions`, `/api/v1/modules`, `/api/v1/protocols`, `POST /api/v1/validate` |
| Research lifecycle | `POST /api/research/preview`, `POST|GET /api/research/run/<id>/handoff`, `POST .../derive` |
| Utilities | `GET /api/health`, `GET /api/mol2d` |

Artifacts are served under `/artifacts/<run-id>/<relative-path>` and module outputs under `/module-artifacts/<job-id>/<relative-path>`; both are path-contained.

## Verification

```bash
python -m pytest tests -q
node --experimental-vm-modules webui/check_js.mjs
```

The browser-level Playwright checks live in `00_workbench/tests/run_evidence_ui.cjs` and `run_module_ui.cjs`.
