# Administrator deployment

This delivery runs on Linux x86-64 or WSL2 with Python 3.11+. Windows PowerShell is not the deployment environment: clone the repository inside WSL2/Linux and follow the steps there. The browser client can be on Windows and use the forwarded/private address.

## 1. Prerequisites

- Git, Bash, Python 3.11 or newer, `python3-venv`, `curl`, `patch`, build tools and CA certificates.
- `micromamba` on `PATH` (or set `MICROMAMBA`). The installer creates isolated environments under the configured prefix.
- An NVIDIA driver visible in the Linux/WSL environment (`nvidia-smi`) for generation and MD. Docking and screening are CPU-capable.
- A CUDA GROMACS executable if membrane MD is required. `deployment/build_gromacs.sh` builds the recorded GROMACS version.
- A new writable installation prefix, a verified model bundle, and a free port.

## 2. Fetch the model bundle

```bash
python3 deployment/fetch_generation_models.py --destination /srv/yuanhe/models-NEW
# Inspect the plan, then download:
python3 deployment/fetch_generation_models.py --destination /srv/yuanhe/models-NEW --execute
```

The helper fetches the pinned Peptide2Mol and REINVENT4 sources and official weights, retains their licenses and verifies the recorded hashes. It writes `models-NEW/model-bundle.json`.

If CUDA GROMACS is missing, build it from the pinned version:

```bash
YUANHE_CC=gcc-12 YUANHE_CXX=g++-12 bash deployment/build_gromacs.sh \
  /srv/yuanhe/gromacs-NEW /usr/local/cuda-12.8 4
```

## 3. Install the workbench

Copy and edit the site file:

```bash
cp deployment/site.example.json /srv/yuanhe/site.json
```

Set `prefix` to a new directory, `model_source` to the verified bundle, `gmx` to the GROMACS executable, and the bind host/port. Keep `host` at `127.0.0.1` unless the site has its own access control.

Plan first, then execute:

```bash
python3 deployment/setup_workbench.py --config /srv/yuanhe/site.json
python3 deployment/setup_workbench.py --config /srv/yuanhe/site.json --execute
```

The plan reports platform, Python, tool, driver, model, free-space and destination checks. A failed check blocks installation. Execution creates the environments, installs the pinned chemistry/web/model dependencies, applies the recorded vendor patches and writes `PREFIX/evidence/deployment.json`.

The installer records the resolved interpreter paths in `deployment/runtime.json`. Do not copy an old run's configuration over this file.

## 4. Start and verify the service

After readiness passes, the installer writes `PREFIX/evidence/start-workbench.sh`. Run it as the installation owner:

```bash
bash /srv/yuanhe/runtime-0.11.0-dev.4/evidence/start-workbench.sh
```

Open <http://127.0.0.1:8777/>. The service has no authentication gateway and is intended for loopback or a privately protected network. Do not expose it publicly.

Verify the service identity and readiness from the source checkout:

```bash
python3 deployment/verify_service.py --url http://127.0.0.1:8777 \
  --expected-commit "$(git rev-parse HEAD)" --out installation_evidence/service.json
```

For a fast local dependency/config report (without starting the service):

```bash
python3 deployment/preflight_doctor.py
```

## 5. Restore and verify model-dependent stages

The UI's **Environment and diagnostics** panel reports the configured Python interpreters and model/tool availability. Generation and membrane MD need the model bundle, CUDA and the recorded environments; docking, visual screening and the workbench UI can run without a GPU.

For the reference Vina control, see `deployment/validate_reference_control.py`. For the real pre-docking model check, see `deployment/validate_predocking.py`. Both write separate evidence outside tracked source.

Do not label a skipped stage as passed. A run keeps its frozen configuration and input hashes; changing code or inputs after a stage starts requires a new run or the explicit revision workflow in the UI.

## 6. Recovery and housekeeping

- Keep the previous installation, tasks and checkpoints when upgrading. Stop new jobs first.
- `deployment/restore_md_checkpoint.py` restores a verified MD checkpoint without editing the production record.
- Detailed environment locks are under `deployment/validation_5090/`; the model pins are in `deployment/model_dependencies.json`; vendor patches are in `deployment/vendor_patches/`.
- Never commit model weights, installed environments, generated trajectories or customer inputs.

## Security and support boundary

This is a single-user research workbench. It has host/origin checks, request limits, path containment and compute leases, but no accounts, roles or multi-tenant isolation. Put it behind the site's own access control if remote access is needed. The repository contains no commercial SLA or validated therapeutic efficacy claim.
