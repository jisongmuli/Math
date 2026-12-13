from plans2 import *
def cases(q,x,ds,ns):
    if x==-1 and not ns:return
    # enumerate how many d>=0 short pairs can merge for each d
    base=[coarse(q,d) for d in ds]+[list(radii(q,n))for n in ns]
    if assign(q,base):return
    from itertools import product
    for mask in product(*[([False,True] if n>=2*q-1 else [False]) for n in ns]):
        extras=[2*q-n for n,b in zip(ns,mask) if b]
        gs=tuple(n for n,b in zip(ns,mask) if not b)
        if x==-1 and not gs:continue
        gs_opt=[[(min(q-2,n//2,2+n-q),)]+list(radii(q,n)) for n in gs]
        all_ds=ds+tuple(extras)
        options=[coarse(q,d)for d in all_ds if d not in (0,1,2)]
        if assign(q,gs_opt+[coarse(q,d)for d in all_ds]):continue
        for c0,c1,c2 in product(*[range(ds.count(d)+1) for d in (0,1,2)]):
            ext=options[:]
            for d,c in enumerate([c0,c1,c2]):
                ext+=[([(q-2,),(6-d,2),(6-d,1,0)] if d>=1 else [(q-2,),(6-d,3),(6-d,2,1)])]*c
                ext+=[[(q-1,),(4-d,1 if d==2 else 2),(4-d,1,0)]]*(all_ds.count(d)-c)
            if not assign(q,gs_opt+ext):
                yield x,tuple(sorted(all_ds)),gs,(c0,c1,c2)
def go(q):
    fail=set()
    for x,ds,ns in states(q):
        for v in cases(q,x,ds,ns):fail.add(v)
    print(q,len(fail),flush=True)
    for v in sorted(fail):print(v)
if __name__=='__main__':
    for q in range(11,17):go(q)
