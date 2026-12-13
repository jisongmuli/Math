"""Build and run all leaf verifications. Uses Python >=3.10 and GCC/Clang/Zig C++17."""
from concurrent.futures import ThreadPoolExecutor, as_completed
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
DATA = HERE / 'certificate.json'
CPP = HERE / 'check.cpp'

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def indices(mask):
    if type(mask) is not int or not 0 < mask < (1 << 14):
        raise ValueError(mask)
    return [str(j) for j in range(14) if mask & (1 << j)]

def dims(task):
    return tuple([m.bit_count() for m in task[1:]] + [0] * (3 - len(task)))

def run_all(compiler, jobs, dest):
    tasks = json.loads(DATA.read_text(encoding='utf-8'))['tasks']
    for t in tasks:
        if len(t) not in (2,3) or not 3 <= t[0] <= 100:
            raise ValueError(t)
        for mask in t[1:]:
            indices(mask)
    with tempfile.TemporaryDirectory() as tmp:
        binaries = {}
        for k, l in sorted({dims(task) for task in tasks}, reverse=True):
            exe = Path(tmp) / ('test%d%d' % (k,l) + ('.exe' if os.name=='nt' else ''))
            subprocess.run(compiler + ['-O3','-std=c++17', f'-DKM={k}', f'-DKM2={l}',
                                       str(CPP), '-o', str(exe)], check=True)
            binaries[k,l] = exe
        print('compiled',len(binaries),'variants',flush=True)

        def run(task):
            n, *masks = task
            args = [str(binaries[dims(task)]),str(n)]
            for mask in masks:
                args.extend(indices(mask))
            p = subprocess.run(args, capture_output=True, text=True)
            s = p.stdout.strip().splitlines()
            if p.returncode or not s or not re.fullmatch('PASS n='+str(n)+' cases=[1-9][0-9]*',s[-1]):
                raise RuntimeError((task,p.returncode,s[-4:],p.stderr))
            return [task,int(s[-1].rsplit('=',1)[1])]

        report = dict(source=digest(CPP),certificate=digest(DATA),verified=[])
        with ThreadPoolExecutor(jobs) as workers:
            pending = [workers.submit(run,t) for t in sorted(tasks,reverse=True)]
            for i, f in enumerate(as_completed(pending),1):
                report['verified'].append(f.result())
                if i%25 == 0 or i==len(tasks):
                    print(i,'/',len(tasks),'passed',flush=True)
        report['verified'].sort()
        dest.write_text(json.dumps(report,indent=None)+'\n',encoding='utf-8')
        print('PASS',len(tasks),'spectra. SHA-256',digest(dest),flush=True)

if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--jobs',type=int,default=3)
    parser.add_argument('--zig',type=Path,help='zig executable, an alternative to g++')
    parser.add_argument('--output',type=Path,default=HERE/'receipt.json')
    args=parser.parse_args()
    cmd=[str(args.zig.resolve()),'c++'] if args.zig else [os.environ.get('CXX','g++')]
    run_all(cmd,args.jobs,args.output)

