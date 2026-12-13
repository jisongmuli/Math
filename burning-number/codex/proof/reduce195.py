"""Prove order 195 conditional on the standard square orders through 169.
Run boundary.py first for the two sets of local spectrum verifications.
All shape tables here are rebuilt, never loaded from a previous run.
"""
from pathlib import Path
import argparse
import os
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from boundary import HERE, inspect
from combine import check

def signatures(two,three,one):
    # two and three denote sums 195 and 196, respectively.
    allowed=[a for a in range(14,98) if a not in one and a not in (26,27)]
    bad={a:sum(1<<s for s in range(1,194-a)
                 if tuple(sorted((a,s+1,195-a-s))) in three) for a in allowed}
    results=set()
    def visit(seq,rem,available,all_sums,without):
        if rem<=25 and not any((mask<<rem)&bad[a] for a,mask in without.items()):
            results.add((rem,*reversed(seq)))
        for x in available:
            if x>rem or bad[x]&all_sums:continue
            if any((mask<<x)&bad[a] for a,mask in without.items()):continue
            other={a:mask|(mask<<x) for a,mask in without.items()}
            other[x]=all_sums
            future=[a for a in available if a<=x and tuple(sorted((x,a,195-x-a))) not in two]
            visit(seq+(x,),rem-x,future,all_sums|(all_sums<<x),other)
    visit((),194,allowed,1,{})
    return results

def main(folder,compiler,workers):
    _,two,three,one=inspect()
    pending=signatures(two,three,one)
    print('Signatures after cuts',len(pending),flush=True)
    check(len(pending)==2016 and all(sum(t)==194 and max(t)<=91 for t in pending))
    base_bans=set(one)|{26,27}
    def build(name):
        exe=folder/(name+('.exe' if os.name=='nt' else ''))
        subprocess.run(compiler+['-O3','-std=c++17','-mavx2',str(HERE/(name+'.cpp')),'-o',str(exe)],check=True)
        return str(exe)
    gen=build('layers')
    terminal=build('terminal')
    def path(label):return str(folder/(label+'.bin'))
    def make(args):
        label,top,external,sums,width=args
        # Each external branch is disjoint from the target branch.
        ban_g=set() if label=='fine' else base_bans.copy()
        ban_f=set()
        for i in range(1,top+1):
            for a in external:
                if tuple(sorted((a,i,195-i-a))) in two:ban_g.add(i)
                if tuple(sorted((a,i+1,195-i-a))) in three:ban_f.add(i)
            if any(tuple(sorted((i,s+1,195-i-s))) in three for s in sums if s):
                ban_g.add(i)
        bans=folder/(label+'.txt')
        bans.write_text(''.join(f'{i} {j}\n' for j,rows in enumerate([ban_f,ban_g])
                                  for i in sorted(rows) if 1<=i<=top),encoding='ascii')
        p=subprocess.run([gen,path(label),str(width),str(top),str(bans)],capture_output=True,text=True)
        check(p.returncode==0 and Path(path(label)).stat().st_size>8,label,p.stderr)
        return label
    def test(rows,label='base',anchor=0,repeat=0):
        if not rows:return set()
        source=folder/'signatures.txt'
        source.write_text(''.join(' '.join(map(str,r))+'\n' for r in sorted(rows)),encoding='ascii')
        cmd=[terminal,path('base'),str(source)]
        if label!='base':cmd.extend([path(label),str(anchor),str(repeat)])
        p=subprocess.run(cmd,capture_output=True,text=True)
        left={tuple(map(int,line.split())) for line in p.stdout.splitlines()}
        check(p.returncode==0 and left<=rows and
              p.stderr.strip()==f'checked {len(rows)} remaining {len(left)}',label,p.stderr)
        print('Pass',label,'anchor',anchor,'duplicate',repeat,'input',len(rows),'left',len(left),flush=True)
        return left
    anchors=[(91,90),(85,84),(73,72),(57,75),(62,56),(76,56)]
    jobs=[('base',90,[],[],1),('fine',61,[],[],0)]
    jobs.extend((str(a),top,[a],[],1) for a,top in anchors)
    special=[(0,16,29,29,29,91),(0,14,14,14,14,14,14,14,14,82)]
    for row in special:
        arms=row[1:-1]
        sums={0}
        for a in arms:sums.update([v+a for v in sums])
        jobs.append(('target'+str(row[-1]),row[-1]-1,arms,sums,1))
    with ThreadPoolExecutor(workers) as pool:
        futures={job[0]:pool.submit(make,job) for job in jobs}
        for label,future in futures.items():
            check(future.result()==label)
            print('Rebuilt',label,flush=True)
    pending=test(pending)
    print('After base',sorted(pending),flush=True)
    for a,_ in anchors:
        for duplicate in [1,0]:
            batch={t for t in pending if min(t[1:].count(a),2)==1+duplicate}
            pending=(pending-batch)|test(batch,str(a),a,duplicate)
    pending=test(pending,'fine')
    print('Before targeted restrictions',sorted(pending),flush=True)
    for t in special:
        if t in pending:
            pending=(pending-{t})|test({t},'target'+str(t[-1]),-t[-1])
    check(not pending,'unresolved',pending)
    print('PASS 195 conditional on the standard square orders through 169. No claim for all orders.')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--zig',type=Path)
    parser.add_argument('--jobs',type=int,default=3)
    opt=parser.parse_args()
    cc=[str(opt.zig.resolve()),'c++'] if opt.zig else [os.environ.get('CXX','g++')]
    with tempfile.TemporaryDirectory() as tmp:
        main(Path(tmp),cc,opt.jobs)

