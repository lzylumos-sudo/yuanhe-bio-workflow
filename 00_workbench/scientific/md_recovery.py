"""MD runtime policy, disk supervision and job-scoped checkpoint copies (Linux)."""
import contextlib
import fcntl
import os
from pathlib import Path
import re
import shutil
import subprocess
import time
import uuid

from . import artifacts as a


def timeout_seconds(config):
    value = (config.get('research') or {}).get('md_task_timeout_seconds',
            config.get('md_task_timeout_seconds', config.get('timeout_seconds', 5184000)))
    if type(value) is not int or value <= 0:
        raise ValueError('MD task timeout must be a positive integer in seconds')
    return value


def persistent(path):
    path = Path(path).resolve()
    if any(path.is_relative_to(root) for root in ('/work', '/tmp', '/var/tmp', '/dev/shm')):
        raise ValueError('Configure a persistent path outside booking scratch: '+str(path))
    return path


def cuda_binary(binary, version):
    if not re.search(r'^\s*GPU support:\s*CUDA\s*$', version, re.I | re.M):
        raise ValueError('GPU execution requires a CUDA GROMACS build; inspect gmx --version')
    return persistent(shutil.which(str(binary)) or binary)


def check_cuda(binary):
    result=subprocess.run([binary,'--version'],capture_output=True,text=True,check=True,timeout=60)
    return cuda_binary(binary,result.stdout+'\n'+result.stderr)

def backup_root(config, folder):
    configured = config.get('md_backup_root') or os.environ.get('YUANHE_MD_BACKUP_ROOT')
    if configured:
        return persistent(configured)
    if Path('/data1').is_mount():
        return Path('/data1/yuanhe-md-checkpoints')
    return persistent(folder).parent/'.md-checkpoints'


def space(path):
    return shutil.disk_usage(path).free / 1024**3


class Checkpoints:
    def __init__(self, folder, dest, prefix, tpr):
        # The open directory FD pins the original booking even if /work is remounted.
        self.folder = Path(folder).resolve()
        self.fd = os.open(self.folder, os.O_DIRECTORY)
        self.source = Path('/proc/self/fd')/str(self.fd)
        self.prefix = prefix
        self.tpr = tpr
        self.dest_root = dest

    def __enter__(self):
        self.stack = contextlib.ExitStack()
        try:
            self.stack.callback(os.close, self.fd)
            lock = self.stack.enter_context((self.source/'.md-task.lock').open('a+'))
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            self.lock_id=os.fstat(lock.fileno())
            marker = self.source/'.md-task-id'
            if not marker.exists():
                marker.write_text(uuid.uuid4().hex)
            task = marker.read_text().strip()
            if not re.fullmatch('[a-f0-9]{32}', task):
                raise ValueError('Invalid MD task identity')
            self.task=task
            self.tpr_stat=(self.source/self.tpr).stat()
            self.dest = self.dest_root/task/self.prefix
            self.dest.mkdir(parents=True, exist_ok=True)
            lock = self.stack.enter_context((self.dest/'.backup.lock').open('a+'))
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            self.seen = {}
            self.hashes = a.read(self.dest/'manifest.json', {}).get('files', {})
            self.copy(self.source/self.tpr, immutable=True)
            return self
        except BaseException:
            self.stack.close()
            raise

    def __exit__(self, *exc):
        self.stack.close()

    def assert_owner(self):
        try:
            tpr_path=self.source/self.tpr
            observed=tpr_path.stat()
            same=(os.path.samestat(self.folder.stat(),os.fstat(self.fd))
                  and os.path.samestat((self.source/'.md-task.lock').stat(),self.lock_id)
                  and (self.source/'.md-task-id').read_text().strip()==self.task
                  and os.path.samestat(observed,self.tpr_stat))
            if same and self._tpr_stamp(observed)!=self._tpr_stamp(self.tpr_stat):
                # cp/scp can truncate and refill an existing inode. Recheck its content
                # before publishing another checkpoint under the original TPR digest.
                expected=self.hashes.get(self.tpr)
                same=(expected is not None and a.digest(tpr_path)==expected
                      and self._tpr_stamp(tpr_path.stat())==self._tpr_stamp(observed))
                if same:
                    self.tpr_stat=observed
        except FileNotFoundError:
            same=False
        if not same:
            raise RuntimeError('MD work directory or booking identity was replaced; previous task stopped')

    @staticmethod
    def _tpr_stamp(info):
        return (info.st_dev,info.st_ino,info.st_size,info.st_mtime_ns,info.st_ctime_ns)

    def copy(self, file, immutable=False):
        if file.is_symlink() or not file.is_file():
            raise ValueError('Missing or unsafe recovery artifact: '+file.name)
        info = file.stat()
        stamp = (info.st_ino, info.st_size, info.st_mtime_ns)
        if self.seen.get(file.name) == stamp:
            return
        temp = self.dest/(file.name+'.'+uuid.uuid4().hex+'.tmp')
        try:
            shutil.copyfile(file, temp)
            after = file.stat()
            if stamp != (after.st_ino, after.st_size, after.st_mtime_ns):
                if immutable:
                    raise RuntimeError('TPR changed during initial backup')
                return
            digest = a.digest(temp)
            if immutable and self.hashes.get(file.name, digest) != digest:
                raise ValueError('Backup TPR identity changed')
            with temp.open('rb') as completed:
                os.fsync(completed.fileno())
            self.assert_owner()
            previous=self.dest/file.name
            if previous.is_file() and self.hashes.get(file.name)!=digest:
                fallback=self.dest/(file.name+'.previous')
                spare=self.dest/(file.name+'.'+uuid.uuid4().hex+'.link')
                try:
                    os.link(previous,spare)
                except OSError:
                    shutil.copyfile(previous,spare)
                spare.replace(fallback)
            temp.replace(previous)
            self.hashes[file.name] = digest
            a.atomic(self.dest/'manifest.json', {'files':self.hashes, 'source':str(self.folder)})
            self.seen[file.name] = stamp
        finally:
            temp.unlink(missing_ok=True)

    def snapshot(self):
        self.assert_owner()
        for file in self.source.glob(self.prefix+'*.cpt'):
            if re.fullmatch(re.escape(self.prefix)+r'(?:\.part\d+)?(?:_prev)?\.cpt', file.name):
                self.copy(file)


def supervised(argv, folder, config, prefix, tpr, **kwargs):
    folder = Path(folder)
    backup = backup_root(config, folder)
    backup.mkdir(parents=True, exist_ok=True)
    remaining = min(space(folder), space(backup))
    if remaining < 120:
        raise RuntimeError(f'MD dispatch blocked: {remaining:.1f} GiB free (120 GiB required)')
    timeout = timeout_seconds(config)
    deadline = time.monotonic()+timeout
    with Checkpoints(folder, backup, prefix, tpr) as guard:
        a.atomic(folder/(prefix+'.runtime.json'), {'timeout_seconds':timeout, 'backup':str(guard.dest),
                 'argv':list(map(str,argv))})
        with subprocess.Popen(argv, cwd=guard.source, **kwargs) as proc:
            try:
                while True:
                    try:
                        result = proc.wait(timeout=min(10,max(.01,deadline-time.monotonic())))
                    except subprocess.TimeoutExpired:
                        remaining = min(space(folder), space(backup))
                        if remaining < 20:
                            proc.kill()
                            raise RuntimeError('Emergency disk threshold reached (20 GiB)')
                        if remaining < 60:
                            raise RuntimeError('Critical disk threshold reached (60 GiB); stopping this MD task')
                        if time.monotonic() >= deadline:
                            raise TimeoutError(f'MD timeout reached after {timeout} seconds')
                        guard.snapshot()
                    else:
                        return result
            finally:
                if proc.poll() is None:
                    proc.terminate()
                    try:
                        proc.wait(timeout=30)
                    except subprocess.TimeoutExpired:
                        proc.kill()
                        proc.wait()
                guard.snapshot()
