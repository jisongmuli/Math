"""Run Linux g++/clang++ checks in a scratch directory, or inspect the archived receipts.
From WSL run 'bash reproduce.sh' if Linux Python is unavailable.
"""
import argparse,hashlib
from pathlib import Path
import subprocess
import tempfile
HERE=Path(__file__).resolve().parent
def ck(a,*msg):
    if not a: raise ValueError(msg)
# Each record describes the two spectra on A, the two spectra on B and the test filenames.
certs=[
("96-A",96,((2,4,7,8,11,13),),("even96","even100"),(0,)),
("98-A",98,((1,3,5,6,7,11,12),(3,5,7,8,10,13)),("trial76","trial70","trial80"),(0,0)),
("98-B",98,((0,3,5,6,7,11,13),(3,4,5,10,11,13)),("trialB","trialB70","trialB7p"),(0,1)),
("97-A",97,((0,1,4,7,9,11,13),(3,5,6,7,11,13)),("adaptiveA97","oddA99","trialB70"),(0,1)),
]
jobs={}
def add(name,n,*tables):
    for T in tables:ck(all(type(x)==int and 0<=x<14 for x in T) and sorted(set(T))==list(T))
    K=len(tables[0]);L=0 if len(tables)==1 else len(tables[1])
    ck(1<=K<=8 and 0<=L<=K and len(tables)<=2 and 3<=n<=100)
    task=(K,L,n,sum(tables,()))
    ck(name not in jobs or jobs[name]==task,name)
    jobs[name]=task
def build():
    for label,n,A,files,peels in certs:
        ck(len(files)==1+len(A) and len(A)==len(peels))
        add(files[0],n,*A)
        for t,fn,peel in zip(A,files[1:],peels):
            other=tuple(x for x in range(14) if x not in t)
            ck(peel in (0,1) and (not peel or other[0]==0))
            add(fn,196-n-peel,other[peel:])
            print(label, t, other, "leaf",peel)
def cmds():
    compiled=set()
    for name,(k,l,n,a) in jobs.items():
        if (k,l) not in compiled:
            yield 'g++ -O3 -std=c++17 -march=native -DKM=%d -DKM2=%d seam.cpp -o "$scratch/s%d%d"'%(k,l,k,l)
            compiled.add((k,l))
        yield '"$scratch/s%d%d" %d %s > "$scratch/%s.log"'%(k,l,n,' '.join(map(str,a)),name)
        yield 'tail -1 "$scratch/%s.log" | grep "^PASS n=%d cases="'%(name,n)
        yield 'test "$(tail -1 "$scratch/%s.log")" = "$(tail -1 %s.log)"'%(name,name)
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--run',action='store_true')
    ap.add_argument('--make-script',action='store_true')
    opt=ap.parse_args()
    build()
    print("sha256 seam.cpp",hashlib.sha256((HERE/'seam.cpp').read_bytes()).hexdigest())
    for name,(k,l,n,a) in jobs.items():
        rows=(HERE/(name+".log")).read_text(encoding="utf-8").splitlines()
        ck(rows[0]==f'n={n} spectrum='+''.join(f'{v},' for v in a),name,'spectrum')
        e=n//2;m=n-1
        ck([int(r.split()[0][2:]) for r in rows if r.startswith('e=')]==list(range(1,e+1)),name,'layers')
        ck([int(r.split()[0][2:]) for r in rows if r.startswith('x=')]==list(range(m//2,(m+2)//3-1,-1)),name,'centroid')
        cases=int(rows[-2].split()[1].split('=')[1])
        ck(cases>0 and rows[-1]==f'PASS n={n} cases={cases}',name,'end')
        print(name,k,l,rows[-1])
    print("Receipts and label partitions OK.",len(jobs),"jobs.")
    content='#!/usr/bin/env bash\nset -eu\ncd "$(dirname "$0")"\nscratch=$(mktemp -d)\n'+"\n".join(cmds())+'\necho "Full rerun passed. Temporary logs and binaries in $scratch"\n'
    if opt.make_script:
        (HERE/'reproduce.sh').write_bytes(content.encode())
    if opt.run:
        subprocess.run(['bash',str(HERE/'reproduce.sh')],cwd=HERE,check=True)
if __name__=="__main__":main()
