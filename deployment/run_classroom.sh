#!/usr/bin/env bash
# Public classroom execution in a fresh output directory on a configured Linux host.
set -euo pipefail
[[ $# == 2 ]] || { echo 'Usage: bash deployment/run_classroom.sh RUNTIME_PREFIX NEW_DIRECTORY' >&2; exit 2; }
root=$(cd "$(dirname "$0")/.." && pwd)
runtime=$(realpath "$1")
mkdir "$2"
dest=$(realpath "$2")
python="$runtime/envs/runtime/bin/python"
export AMBERHOME="$runtime/envs/runtime"
export PATH="$AMBERHOME/bin:$PATH"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4
export LD_LIBRARY_PATH="/usr/local/cuda-12.8/lib64:$AMBERHOME/lib:${LD_LIBRARY_PATH:-}"
case_dir="$dest/dhfr"
control="$dest/control"
tools="$root/deployment"
run_id="class_$(date +%Y%m%d_%H%M%S)_$$"
cd "$root/01_molecule_generation"
test ! -e "runs/$run_id"
printf '%s\n' "$run_id" > "$dest/run_id"
git -C "$root" rev-parse HEAD > "$dest/commit"
"$python" "$tools/validate_reference_control.py" --vina "$runtime/bin/vina" --out "$control"
for stage in generate dock; do
    "$python" "$tools/classroom_dhfr.py" --root "$root" --runtime "$runtime" --out "$case_dir" --control "$control" "$stage"
done
mkdir "$case_dir/amber01"
(
    cd "$case_dir/amber01"
    "$python" "$tools/classroom_amber.py" ../docking "$root/02_docking/data/prepared/demo_1drf/receptor_prepared.pdb"
)
"$python" -u "$tools/classroom_md.py" "$case_dir/amber01" "$case_dir/md01"
"$python" "$tools/classroom_analyze.py" "$case_dir/md01"
for stage in prepare hypotheses; do
    "$python" murj_pipeline.py --run-id "$run_id" "$stage"
done
"$python" murj_pipeline.py --run-id "$run_id" generate-seeds --executable "$runtime/envs/peptide2mol/bin/python"
"$python" "$tools/classroom_report.py" --run "$PWD/runs/$run_id" --control "$control" --case "$case_dir" --output "$dest/classroom.html"
echo "Open $dest/classroom.html"
