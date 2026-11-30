"""Stage a verified checkpoint and TPR from a booking backup into a new directory."""
import argparse
import json
import os
from pathlib import Path
import shutil
import tempfile
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'00_workbench'))
from scientific import artifacts
from scientific.md_recovery import check_cuda


def restore(backup,target,checkpoint,gmx):
    manifest=json.loads((backup/'manifest.json').read_text())['files']
    tprs=[name for name in manifest if name.endswith('.tpr')]
    if len(tprs)!=1 or checkpoint not in manifest or not checkpoint.endswith('.cpt'):
        raise ValueError('Choose one checkpoint recorded with the original TPR')
    gmx=str(check_cuda(gmx))
    if target.exists():raise ValueError('Recovery destination must be new')
    target.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as stage:
        folder=Path(stage)/'recovered'
        folder.mkdir()
        for name in (tprs[0],checkpoint):
            if Path(name).name!=name:raise ValueError('Unexpected artifact path')
            original=artifacts.within(backup,name)
            if artifacts.digest(original)!=manifest[name]:
                original=artifacts.within(backup,name+'.previous')
            shutil.copyfile(original,folder/name)
            if artifacts.digest(folder/name)!=manifest[name]:raise ValueError('Backup hash mismatch: '+name)
        command=[gmx,'mdrun','-s',tprs[0],'-cpi',checkpoint,'-deffnm','continued','-noappend','-nb','gpu']
        artifacts.atomic(folder/'recovery.json',{'source':str(backup),'files':{k:manifest[k] for k in [tprs[0],checkpoint]},'argv':command})
        folder.rename(target)
    return command


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('backup',type=Path);ap.add_argument('destination',type=Path)
    ap.add_argument('--checkpoint',required=True);ap.add_argument('--gmx',required=True)
    args=ap.parse_args()
    import shlex
    print('cd '+shlex.quote(str(args.destination.resolve()))+' && '+shlex.join(restore(args.backup,args.destination,args.checkpoint,args.gmx)))
