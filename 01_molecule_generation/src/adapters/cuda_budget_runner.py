"""Start a CUDA model with an explicit PyTorch allocator limit before model import."""
import json
import runpy
import sys

def enforce(torch, limit_mib):
    if type(limit_mib) is not int or limit_mib<=0:
        raise ValueError('GPU allocator limit must be a positive integer MiB')
    if not torch.cuda.is_available():
        raise RuntimeError('CUDA unavailable; bounded GPU launch will not fall back to CPU')
    total=int(torch.cuda.get_device_properties(0).total_memory)
    limit=limit_mib*1024**2
    free,_=torch.cuda.mem_get_info(0)
    if limit>=total or free<limit+1024**3:
        raise RuntimeError('Insufficient free CUDA memory for allocator limit plus 1024 MiB reserve')
    torch.cuda.set_per_process_memory_fraction(limit/total,0)
    print(json.dumps({'pytorch_allocator_limit_mib':limit_mib,'free_mib':free//1024**2,
        'reserve_mib':1024,'scope':'PyTorch allocator only, not a total GPU memory quota'}),flush=True)

def main():
    if len(sys.argv)<3 or not sys.argv[1].isdecimal():
        raise ValueError('Usage: cuda_budget_runner.py LIMIT_MIB MODEL_SCRIPT [ARGS...]')
    import torch
    enforce(torch,int(sys.argv[1]))
    sys.argv=sys.argv[2:]
    runpy.run_path(sys.argv[0],run_name='__main__')

if __name__=='__main__':main()
