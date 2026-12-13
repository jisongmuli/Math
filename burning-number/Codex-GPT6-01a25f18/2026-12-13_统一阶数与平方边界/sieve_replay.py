"""Reproduce this round's supplementary 196-vertex screen.
Default: check the archive and counts. Use --run from Windows with the named WSL
distribution, or from Linux, to rebuild all layers in a fresh temporary folder.
Assumes H and the previous proof directory's local spectra, as specified in 09.
"""
from pathlib import Path
import argparse,subprocess,tempfile,os,zipfile,sys,shutil
from collections import Counter
from itertools import chain
here=Path(__file__).resolve().parent
def check(ok,tag):
    if not ok:raise ValueError(tag)
def records(file):
    return [tuple(map(int,r.split())) for r in file.read_text().splitlines()]
def audit():
    with zipfile.ZipFile(here/'原始枚举与中间层.zip') as z:
        check(z.testzip() is None,'archive')
        for a,n in [('all.txt',3690455),('tri.txt',2541273)]:
            with z.open(a) as inp:check(sum(1 for _ in inp)==n,a)
    prior=None
    for a,n in [('pending0.txt',242773),('pending1.txt',169716),('left96.txt',22563),('leftfine.txt',16966),('leftpre.txt',16966),('merged.dat',4569),('final.dat',3055)]:
        seq=records(here/a);curr=set(seq)
        check(len(seq)==len(curr)==n,a)
        check(all(sum(t)==195 and list(t[1:])==sorted(t[1:]) for t in seq),a)
        if prior is not None:check(curr<=prior,a)
        prior=curr;print(a,n)
    for i in range(3):
        a=records(here/f'batch{i}.dat');b=records(here/f'remain{i}.dat')
        check(a==records(here/'leftpre.txt')[i::3] and set(b)<=set(a),i)
        check((here/f'batch{i}.log').read_text().strip()==f'checked {len(a)} remaining {len(b)}',i)
    check(set(chain.from_iterable(records(here/f'remain{i}.dat') for i in range(3)))==set(records(here/'merged.dat')),'merge')
    csv=(here/'候选重心记录.csv').read_text(encoding='utf-8-sig').splitlines()[1:]
    check(sorted(prior)==[tuple(map(int,s.rstrip(',').split(','))) for s in csv],'csv')
    print('Long branches',dict(sorted(Counter(len(t)-1 for t in prior).items())))
    print('Archive counts and subset checks PASS.')
def run(d):
    # Run commands at a separate location, without replacing archived files.
    for file in ['types196.py','filter196.py','upgrade.py','ban.txt','layers196.cpp','pre196.cpp','pairs196.cpp','last196.cpp']:
        data=(here/file).read_text(encoding="utf-8")
        if file.endswith('.py'):data=data.replace('../../codex',str(here.parent.parent/'codex').replace(chr(92),'/'))
        (d/file).write_text(data,encoding='utf-8')
    prefix=['wsl.exe','-d','SQL-QED-Noble','--'] if os.name=='nt' else []
    def call(cmd,out=None):
        print(*cmd,flush=True)
        if out is None:subprocess.run(cmd,cwd=d,check=True)
        else:
            with open(d/out,'wb') as dest:subprocess.run(cmd,cwd=d,stdout=dest,check=True)
    call([sys.executable,'types196.py'])
    call([sys.executable,'upgrade.py'])
    for name in ['layers196','pre196','pairs196','last196','upgrade196']:
        call(prefix+['g++','-O3','-std=c++17','-mavx2',name+'.cpp','-o',name])
    for name,mode in [('base','1'),('fine','0')]:
        call(prefix+['./layers196',name+'.bin',mode,'97','ban.txt'],name+'.log')
    for name,source,dest in [('pre196','all.txt','pending0.txt'),('pairs196','pending0.txt','pending1.txt')]:
        call(prefix+['./'+name,'base.bin',source],dest)
    call([sys.executable,'filter196.py','96'])
    for name,source,dest in [('pairs196','left96.txt','leftfine.txt'),('pre196','leftfine.txt','leftpre.txt'),('last196','leftpre.txt','merged.dat'),('upgrade196','merged.dat','final.dat')]:
        call(prefix+['./'+name,'fine.bin',source],dest)
    check(sorted(records(d/'final.dat'))==sorted(records(here/'final.dat')),'final rows')
    print('Full supplementary screen PASS')
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--run',action='store_true');opt=a.parse_args()
    audit()
    if opt.run:
        with tempfile.TemporaryDirectory(prefix='bnc196-') as d:run(Path(d))
