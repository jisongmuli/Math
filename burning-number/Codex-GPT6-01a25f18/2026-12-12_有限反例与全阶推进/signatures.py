from itertools import combinations_with_replacement as cwr
from functools import lru_cache
from collections import Counter
import sys
def numlist(low,hi,g,N):
    if g==0:
        if N==0:yield ()
        return
    for n in range(max(low,N-(g-1)*hi),min(hi,N//g)+1):
        for ns in numlist(n,hi,g-1,N-n):
            yield (n,)+ns
def states(q):
    for x in range(-1,3):
        for g in range(6-x):
            l=x+g-1
            for u in range(1,(q*q-x-g*q)//(2*q-4)+1):
                if u*(2*q-l)+g*(2*q+1-l)<q*q-x: continue
                for ds in cwr(range(l,5),u):
                    N=q*q-x-2*q*u+sum(ds)
                    if not g*q<=N<=g*(2*q+1-l): continue
                    for ns in numlist(q,2*q+1-l,g,N):yield x,ds,ns
def fit(q,j):
    return len(j)<=q and all(r<=q-i-1 for i,r in enumerate(sorted(j,reverse=True)))
def rough(q,ds,ns):
    labels=[]
    for d in ds:
        labels.extend((6-d, max(0,(5-d)//2) if d!=0 else 3))
    if not ns and not ds:return True
    for n in ns:labels.append(min(n-q+2,n//2,q-1))
    return fit(q,labels)
def counts(q):
    cnt=Counter()
    for x,ds,ns in states(q):
        cnt[(len(ns), 2*len(ds)+len(ns)-q)]+=1
    print(q,sum(cnt.values()),dict(cnt),flush=True)
if __name__=='__main__':
    for q in range(int(sys.argv[1]),int(sys.argv[2])+1):counts(q)
