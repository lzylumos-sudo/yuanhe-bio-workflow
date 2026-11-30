#!/usr/bin/env bash
# Start the independent SUDO workbench with durable data and installed scientific tools.
set -euo pipefail
src=$(cd "$(dirname "$0")/.." && pwd -P)
cd "$src"
data=${YUANHE_PERSISTENT_ROOT:?Set YUANHE_PERSISTENT_ROOT to the mounted SUDO project directory}
[[ "$data" = /* ]] || { echo 'Use an absolute persistent project directory' >&2; exit 2; }
export PYTHONPATH="$src/00_workbench${PYTHONPATH:+:$PYTHONPATH}"
python3 - "$data" <<'PY'
import json,sys
from pathlib import Path
from scientific.md_recovery import check_cuda,persistent
config=json.loads(Path('deployment/runtime.json').read_text())
persistent(sys.argv[1])
for key in ('md_python','chem_python'):
    if not persistent(config[key]).is_file():raise SystemExit('Missing persistent environment: '+key)
print('CUDA GROMACS:',check_cuda(config['gmx']))
PY
export YUANHE_WORKFLOW_RUNS="$data/workflow_runs" YUANHE_MODULE_JOBS="$data/module_jobs"
export YUANHE_MD_BACKUP_ROOT="$data/checkpoint-backups" PSI_SCRATCH="${PSI_SCRATCH:-$data/psi-scratch}"
mkdir -p "$YUANHE_WORKFLOW_RUNS" "$YUANHE_MODULE_JOBS" "$YUANHE_MD_BACKUP_ROOT" "$PSI_SCRATCH"
md_python=$(python3 -c "import json; print(json.load(open('deployment/runtime.json'))['md_python'])")
export PATH="$(dirname "$md_python"):$PATH"
for tool in antechamber parmchk2 tleap; do command -v "$tool" >/dev/null || { echo "Missing AmberTools: $tool" >&2; exit 2; }; done
if [[ ${1:-} == --check ]]; then df -Ph "$data" "$PSI_SCRATCH"; exit 0; fi
exec bash "$src/start_linux.sh" "$@"
