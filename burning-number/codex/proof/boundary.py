"""Additional exact-size cuts. No assumption on smaller burning numbers."""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import argparse
import json
import os
import spectra as sp
from combine import FULL, check, failures, read_cert

HERE=sp.HERE
EXTRA=HERE/'extra.json'
REC=HERE/'extra_receipt.json'

def read_both():
    read_cert(HERE/'receipt.json')
    log=json.loads(REC.read_text(encoding='utf-8'))
    ex=json.loads(EXTRA.read_text(encoding='utf-8'))['tasks']
    check(log['source']==sp.digest(sp.CPP) and log['certificate']==sp.digest(EXTRA),'hash')
    check(sorted(ex)==sorted(t for t,c in log['verified'] if type(c) is int and c>0),'extra tasks')
    print('Additional local tests',len(ex))
    return json.loads(sp.DATA.read_text(encoding='utf-8'))['tasks']+ex

def triples(tasks):
    single=defaultdict(int)
    dual=defaultdict(int)
    for n,q,*alt in tasks:
        if not alt:single[q]=max(single[q],n)
        else:dual[q,alt[0]]=max(dual[q,alt[0]],n)
    by_mask=defaultdict(list)
    for r,s in combinations(sorted(single),2):
        if r&s:continue
        q=FULL^r^s
        if q:
            by_mask[q].append((r,s))
            by_mask[q].append((s,r))
    plans={}
    def add(x,y,z,*rows):
        if x+y+z<195:return
        for q,r,s in rows:
            check(q+r+s==FULL and not ((q&r)|(q&s)|(r&s)))
            check(single[r]>=y and single[s]>=z)
        if len(rows)==1:check(single[rows[0][0]]>=x)
        else:check(dual[rows[0][0],rows[1][0]]>=x)
        plans.setdefault(tuple(sorted((x,y,z))),[[x,y,z],*rows])
    for q,x in single.items():
        for r,s in by_mask[q]:add(x,single[r],single[s],[q,r,s])
    for (q,u),x in dual.items():
        for r,s in by_mask[q]:
            if x+single[r]+single[s]<195:continue
            for v,w in by_mask[u]:
                add(x,min(single[r],single[v]),min(single[s],single[w]),[q,r,s],[u,v,w])
    check(max(map(sum,plans))<=196,'path bound')
    return plans

def exact(plans,n):
    out=set()
    for row in plans:
        if sum(row)==n:out.add(row)
        if sum(row)==n+1:
            for i in range(3):
                r=list(row)
                r[i]-=1
                if r[i]>0:out.add(tuple(sorted(r)))
    return out

def prove_pairs(trips):
    # Only test the listed candidates. Every successful one gives a sufficient condition.
    possible=[51,54,55,56,60,64,65,66,68,69,70,71,72,74,75,78,79,80,83,84,86,87,88,89,90,92,93,94,95,96,97]
    for x in possible:
        y=195-x
        def ok(u,v):return tuple(sorted((x,u,v))) in trips
        check(next(failures(y,ok),None) is None,'bad pair',x,y)
    return possible

def inspect():
    plans=triples(read_both())
    a,b=exact(plans,195),exact(plans,196)
    single=prove_pairs(a|b)
    print('195 vertex trees, one-edge cut smaller orders',len(single),single)
    print('Two-edge cut order triples at 195 and 196 vertices',len(a),len(b))
    return plans,a,b,single

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--jobs',type=int,default=3)
    parser.add_argument('--zig',type=Path)
    parser.add_argument('--reuse',action='store_true')
    opt=parser.parse_args()
    if not opt.reuse:
        sp.run_all([str(opt.zig.resolve()),'c++'] if opt.zig else [os.environ.get('CXX','g++')],
                   opt.jobs,HERE/'receipt.json')
        sp.DATA=EXTRA
        try:
            sp.run_all([str(opt.zig.resolve()),'c++'] if opt.zig else [os.environ.get('CXX','g++')],
                       opt.jobs,REC)
        finally:
            sp.DATA=HERE/'certificate.json'
    plans,a,b,single=inspect()
    data={'orders195':single,'triples195':sorted(a),'triples196':sorted(b),
          'plans':[plans[k] for k in sorted(plans)]}
    (HERE/'cuts.json').write_text(json.dumps(data)+'\n',encoding='utf-8')
    print('PASS sufficient conditions only.')


