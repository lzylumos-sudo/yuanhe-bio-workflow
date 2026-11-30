"""Read OptKing's per-step table and stop only this candidate's HF worker."""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess

NUMBER = r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][-+]?\d+)?'
ROW = re.compile(r'^\s*(\d+)\s+'+NUMBER+r'\s+'+NUMBER+r'\s*[*o]?\s+('+NUMBER+r')\s*[*o]?\s+'+NUMBER+r'\s*[*o]?\s+'+NUMBER+r'\s*[*o]?\s+'+NUMBER+r'\s*[*o]?\s*~\s*$')
THRESHOLD = 1.5e-5


class NonConverged(ValueError):
    pass


def plateau(rows, window=30):
    tail = rows[-window:]
    if len(tail) != window or tail[-1][0]-tail[0][0] != window-1:
        return False
    forces = [x[1] for x in tail]
    return min(forces) > 10*THRESHOLD and max(forces) <= 1.05*min(forces)


def run_worker(argv, out, log, env):
    scratch = Path(env['PSI_SCRATCH'])
    def free():
        return min(shutil.disk_usage(path).free for path in (scratch,out))/1024**3
    if free() < 120:
        raise RuntimeError('QM dispatch blocked: under 120 GiB free on scratch/output')
    telemetry = out/'optimization.json'
    psi_log = out/'psi4.log'
    # A retry must not consume the previous attempt's convergence table.
    if psi_log.exists():
        import time
        psi_log.rename(out/f'psi4.previous.{time.time_ns()}.log')
    rows = []
    offset = 0
    with subprocess.Popen(argv, stdout=log, stderr=subprocess.STDOUT, env=env) as proc:
        try:
            while True:
                try:
                    status = proc.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    status = None
                if psi_log.exists():
                    with psi_log.open('rb') as lines:
                        lines.seek(offset)
                        for line in lines:
                            if not line.endswith(b'\n'):
                                break
                            offset += len(line)
                            m = ROW.match(line.decode('ascii',errors='replace'))
                            if m:
                                step, force = int(m[1]), float(m[2])
                                if rows and step <= rows[-1][0]:
                                    rows = []
                                rows.append([step,force])
                reason = 'force_plateau' if status is None and plateau(rows) else 'monitoring'
                if status == 0:
                    reason = 'completed'
                elif status is not None:
                    reason = 'optimization_nonconvergence' if (out/'qm_nonconverged.json').exists() else 'worker_error'
                telemetry.write_text(json.dumps({'status':reason,'max_force_threshold_au':THRESHOLD,
                    'window_steps':30,'max_spread_fraction':.05,'min_threshold_multiple':10,
                    'steps_and_max_force_au':rows}, indent=2))
                if reason in ('force_plateau','optimization_nonconvergence'):
                    raise NonConverged(reason+'; see '+str(telemetry))
                if status is not None:
                    if status:
                        raise RuntimeError('HF/RESP worker failed; inspect '+str(out/'driver.log'))
                    return
                available = free()
                if available < 20:
                    proc.kill()
                    raise RuntimeError('QM emergency disk threshold reached (20 GiB)')
                if available < 60:
                    raise RuntimeError('QM critical disk threshold reached (60 GiB)')
        finally:
            if proc.poll() is None:
                proc.terminate()
                try:
                    proc.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    proc.kill()
