"""Check all uses of the local spectra and all integer centroid decompositions."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import json

from spectra import HERE, CPP, DATA, digest, run_all
import os

FULL=(1<<14)-1
N=194

def check(condition, *msg):
    if not condition:
        raise ValueError(msg)

def read_cert(receipt):
    data=json.loads(DATA.read_text(encoding='utf-8'))
    log=json.loads(receipt.read_text(encoding='utf-8'))
    check(log['source']==digest(CPP) and log['certificate']==digest(DATA),'hash')
    tasks=data['tasks']
    check(sorted(tasks)==sorted(t for t,c in log['verified'] if type(c) is int and c>0),'missing tasks')
    check(len({tuple(t) for t in tasks})==len(tasks),'duplicate')
    standard={q:n for n,q in (t for t in tasks if len(t)==2)}
    dual={(q,r):n for n,q,r in (t for t in tasks if len(t)==3)}
    print('Single spectra',len(standard),'paired spectra',len(dual))
    def valid(row):
        check(all(type(q) is int and 0<q<=FULL for q in row),row)
        check(sum(row)==FULL and all(q&r==0 for q,r in combinations(row,2)),row)
    direct=set()
    for sizes,*rows in data['splits']:
        check(len(sizes) in (2,3) and all(type(n) is int and 0<n<=N for n in sizes),sizes)
        check(len(rows) in (1,2) and all(len(r)==len(sizes) for r in rows),rows)
        for r in rows:
            valid(r)
        if len(rows)==2:
            check(dual.get((rows[0][0],rows[1][0]),0)>=sizes[0],'choice',rows,sizes)
        for r in rows:
            for n,q in list(zip(sizes,r))[len(rows)-1:]:
                check(standard.get(q,0)>=n,'single',n,q)
        direct.add(tuple(sorted(sizes)))
    pairs={tuple(t) for t in data['pairs']}
    check(all(1<=x<=y<N and x+y in (N,N+1) for x,y in pairs),'pairs')
    print('Direct plans',len(data['splits']),'including',sum(len(row)==3 for row in data['splits']),'with a choice')
    return direct,pairs

def failures(order, works):
    """All possible surviving sorted centroid branch lists. An empty result proves coverage."""
    m=order-1
    check(m>=2,'small order')
    allowed=[d for d in range(1,order//2+1) if not works(d,order-d)]
    forbidden={s for s in range(1,m) if works(s+1,order-s)}
    mask=sum(1<<s for s in forbidden)
    # A bad list has neither a successful single-branch cut nor a successful subset.
    # Even a prefix of the remaining terms must avoid all the forbidden sums.
    def visit(previous,rem,sums):
        if not rem:
            yield ()
            return
        options=[x for x in allowed if x<=min(previous,rem) and not ((sums<<x)&mask)]
        if not options:return
        reachable=1
        for u in range(1,rem+1):
            if u in forbidden:continue
            if any((reachable>>(u-x))&1 for x in options if x<=u):reachable |= 1<<u
        if (reachable>>rem)&1:
            for x in options:
                for tail in visit(x,rem-x,sums|(sums<<x)):
                    yield (x,)+tail
    return visit(order//2,m,1)

def verify(receipt):
    direct,pairs=read_cert(receipt)
    # For each possible two smaller orders of a triple, store the largest third order.
    table={}
    for row in direct:
        if len(row)!=3:continue
        a,b,c=row
        for i in range(1,a+1):
            for j in range(i,b+1):
                table[i,j]=max(table.get((i,j),0),c)
    def covered(*args):
        if len(args)==2:
            u,v=sorted(args)
            return any(len(r)==2 and r[0]>=u and r[1]>=v for r in direct)
        i,j,k=sorted(args)
        return table.get((i,j),0)>=k
    counts=Counter()
    for x,y in sorted(pairs):
        if covered(x,y):
            counts['direct']+=1
            continue
        for keep,split in ((x,y),(y,x)):
            bad=next(failures(split,lambda u,v: covered(keep,u,v)),None)
            if bad is None:
                counts['split larger' if split==y else 'split smaller']+=1
                break
        else:
            raise ValueError(('unproved pair',x,y,bad))
    print('Certified order pairs',len(pairs),dict(counts))
    def paired(u,v):
        return tuple(sorted((u,v))) in pairs
    tail=[]
    for L in failures(N,paired):
        check(sum(L)==N-1 and max(L)<=N//2,L)
        trip=None
        for i,a in enumerate(L):
            others=L[:i]+L[i+1:]
            # Cut off a and b as two complete branches, retaining the centroid elsewhere.
            for b in others:
                if a+b<N and covered(a,b,N-a-b):
                    trip=(a,b,N-a-b)
                    break
            if trip:break
            # Cut off a, and split the rest into two groups sharing the centroid.
            vals={0}
            for z in others:vals=vals|{x+z for x in vals}
            for b in sorted(vals):
                if 0<b<N-a-1 and covered(a,b+1,N-a-b):
                    trip=(a,b+1,N-a-b)
                    break
            if trip:break
        check(trip is not None,'unproved centroid list',L)
        tail.append((L,trip))
    print('Residual lists',len(tail))
    for L,t in tail:print(L,'->',t)
    print('PASS. Every tree on at most',N,'vertices is covered by the 14 radii 0 through 13.')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--jobs',type=int,default=3)
    parser.add_argument('--zig',type=Path)
    parser.add_argument('--reuse',action='store_true',help='reuse the receipt and check the combination only')
    parser.add_argument('--receipt',type=Path,default=HERE/'receipt.json')
    opt=parser.parse_args()
    if not opt.reuse:
        cmd=[str(opt.zig.resolve()),'c++'] if opt.zig else [os.environ.get('CXX','g++')]
        run_all(cmd,opt.jobs,opt.receipt)
    verify(opt.receipt)

