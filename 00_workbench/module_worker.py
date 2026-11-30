"""Isolated independent-module worker, launched by the UI job manager."""
import argparse
from contextlib import ExitStack
import os
import time
import traceback
from webui import workflow as w
from webui import module_jobs as jobs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--run-id', required=True)
    ap.add_argument('--operation', required=True)
    args = ap.parse_args()
    if not args.operation.isdigit():
        raise ValueError('Invalid operation')
    d, req = jobs.verified(args.run_id)
    out = d/'operations'/args.operation
    rec = w.read(out/'operation.json')
    if not rec or rec['status'] != 'running':
        return 1
    from scientific import worker_processes
    worker_processes.install()
    try:
        if jobs.execution_revision(d,req['module']) != rec.get('md_execution_revision',{}):
            raise ValueError('Source changed before module execution')
        if req['module'] in {'md','md_tpr'} and not req['config'].get('md_task_timeout_seconds'):
            from scientific.md_recovery import timeout_seconds
            timeout=timeout_seconds(w.defaults())
            req={**req,'config':{**req['config'],'md_task_timeout_seconds':timeout}}
        from scientific.module_adapters import execute
        with ExitStack() as leases:
            gpu_operation=(req['module']=='md' and rec['action'] in {'build','run'}) or (req['module']=='md_tpr' and req['parameters'].get('device')=='gpu')
            if gpu_operation:
                from research.resources import md_gpu_session
                resources={'md_gpu_min_free_mib':req['parameters'].get('md_gpu_min_free_mib',0),'md_concurrency':1}
                leases.enter_context(md_gpu_session(d,resources,out/'gpu_admission.json'))
            result = execute(d, req, rec, out)
        w.atomic(out/'result.json', {'scope': jobs.SCOPE, 'candidate_qualified': False, 'result': result})
        if w.read(out/'operation.json')['status'] == 'running':
            w.atomic(out/'operation.json', {**w.read(out/'operation.json'), 'status': 'blocked' if result.get('status') == 'blocked_by_strict_preflight' else 'completed', 'ended': time.time()})
        return 0
    except Exception as exc:
        traceback.print_exc()
        if w.read(out/'operation.json')['status'] == 'running':
            w.atomic(out/'operation.json', {**w.read(out/'operation.json'), 'status': 'failed',
                                           'error': str(exc), 'ended': time.time()})
        return 1
    finally:
        worker_processes.stop_children(worker_processes.descendants(os.getpid()))


if __name__ == '__main__':
    raise SystemExit(main())
