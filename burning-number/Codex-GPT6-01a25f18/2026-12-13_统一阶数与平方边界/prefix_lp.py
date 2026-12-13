from prefix import *
import numpy as np
from scipy.optimize import linprog
def grow(n):
    def rec(m,p):
        if not m: yield p;return
        for i in range(1,m+1):
            for q in ts[i]:
                if not p or q>=p[-1]:yield from rec(m-i,p+(q,))
    ts=[[],[()]]
    for i in range(2,n+1):
        ts.append(list(rec(i-1,())))
        yield i,ts[i]
def lp(k,limit):
    orders=[p for p in permutations(range(k)) if p[0]<p[-1]]
    mat={}
    for pi,p in enumerate(orders):
        for order in (p,p[::-1]):
            mask=0
            for j in order:
                mat.setdefault((mask,j),np.zeros(len(orders),dtype=int))[pi]+=1
                mask+=1<<j
    rows={}
    for n,ts in grow(limit):
        worst=(-1,())
        for T in ts:
            err=np.zeros(len(orders),dtype=int)
            for s,j,width,c,w,d,z in costs(T,k):
                err+=mat[s,j]*(width+c-n)
            if err.max()<=0:continue
            worst=max(worst,(err.mean()/2,T))
            rows[tuple(err)]=(n,T)
        if rows:
            A=np.array(list(rows))/2
            prob=linprog([0]*len(orders)+[1],A_ub=np.c_[A,-np.ones(len(A))], b_ub=np.zeros(len(A)),A_eq=[[1]*len(orders)+[0]],b_eq=[1])
            print(k,n,len(ts),len(rows),worst,prob.fun,[(orders[i],round(w,4)) for i,w in enumerate(prob.x[:-1]) if w>0.0001][:12],flush=True)
if __name__=='__main__':
    import sys
    lp(int(sys.argv[1]),int(sys.argv[2]))
