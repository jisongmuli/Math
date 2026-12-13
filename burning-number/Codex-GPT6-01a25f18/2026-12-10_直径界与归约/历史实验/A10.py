from math import ceil,log
import numpy as np
from scipy.optimize import linprog
rng=np.random.default_rng(20261210)

def verify(R,M,N):
    groups=[]
    entries=[]
    amounts=[]
    for g in range(N):
        count=int(rng.integers(2,10))
        weights=rng.random(count)
        weights/=sum(weights)
        for w in weights:
            amount=int(rng.integers(1,M+1))
            entries.append(tuple(sorted(rng.integers(0,R+1,amount).tolist())))
            groups.append(g)
            amounts.append(w)
    groups=np.array(groups)
    n=len(groups)
    amounts=np.array(amounts)
    hist=np.zeros((R+1,n))
    for i,values in enumerate(entries):
        for j in values: hist[j,i]+=1
    groups_mat=np.array([(groups==g).astype(float) for g in range(N)])
    A=np.vstack([groups_mat,hist])
    result=linprog(rng.normal(size=n),A_eq=A,b_eq=A@amounts,bounds=(0,1),method='highs-ds')
    assert result.success
    x=result.x
    start=hist@x
    assert np.count_nonzero(x>1e-7)<=N+R+1
    rounds=0
    while True:
        free=np.flatnonzero((x>1e-7) & (x<1-1e-7))
        F=len(free)
        if F==0:break
        original=hist@x
        occurrences=sorted(((r,p) for p,i in enumerate(free) for r in entries[i]),reverse=True)
        used=[(groups[free]==g).astype(float) for g in set(groups[free])]
        for index in range(len(occurrences)//(4*M)):
            row=np.zeros(F)
            for r,p in occurrences[index*4*M:(index+1)*4*M]:row[p]+=1
            used.append(row)
        A=np.array(used)
        result=linprog(rng.normal(size=F),A_eq=A,b_eq=A@x[free],bounds=(0,1),method='highs-ds')
        assert result.success
        x[free]=result.x
        current=hist@x
        assert np.max(np.abs(np.cumsum((current-original)[::-1])))<=4*M+1e-6
        assert np.count_nonzero((x>1e-7)&(x<1-1e-7))<=3*F//4
        rounds+=1
    assert np.max(np.abs(groups_mat@x-1))<1e-7
    assert np.max(np.abs(np.cumsum(((hist@x)-start)[::-1])))<=rounds*4*M+1e-6
    return rounds
runs=[verify(int(rng.integers(5,80)),int(rng.integers(6,24)),int(rng.integers(4,44))) for _ in range(60)]
print('All 60 synthetic rounding stress checks passed; maximum number of rounding stages:',max(runs))
