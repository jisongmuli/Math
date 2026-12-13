"""Look for exact fractional/integer disagreements on trees with fixed k."""
from functools import lru_cache
import networkx as nx
import numpy as np
from scipy.optimize import linprog

def balls(T,k):
    V=list(T)
    D=np.asarray(nx.floyd_warshall_numpy(T,nodelist=V))
    masks=[]
    for r in range(k):
        B=set(sum(1<<i for i,d in enumerate(row) if d<=r) for row in D)
        masks.append(sorted([b for b in B if not any(a!=b and a|b==a for a in B)]))
    return masks

def integer(n,B):
    @lru_cache(None)
    def solve(s,mask):
        if not mask:return True
        if not s:return False
        counts=[[(r,b) for r in s for b in B[r] if (b>>v)&1] for v in range(n) if (mask>>v)&1]
        for r,b in min(counts,key=len):
            if solve(tuple(i for i in s if i!=r),mask & ~b):return True
        return False
    return solve(tuple(range(len(B))),2**n-1)

def frac(n,B):
    L=[(r,b) for r in range(len(B)) for b in B[r]]
    c=np.ones(len(L))
    U=np.array([[float(r==i) for r,b in L] for i in range(len(B))]+[[-float((b>>v)&1) for r,b in L] for v in range(n)])
    res=linprog(c,A_ub=U,b_ub=[1]*len(B)+[-1]*n)
    if res.success:return [(r,tuple(i for i in range(n) if b>>i&1),round(x,6)) for (r,b),x in zip(L,res.x) if x>1e-7]

def spider(lengths):
    T=nx.Graph()
    j=1
    for l in lengths:
        nx.add_path(T,[0]+list(range(j,j+l)))
        j+=l
    return T

def parts(n,m=1):
    if not n:yield ()
    for j in range(m,n+1):
        for p in parts(n-j,j):yield (j,)+p

if __name__=='__main__':
    import sys
    k=int(sys.argv[1])
    for n in range(k*k+1,k*k+3*k+1):
        print('n',n,flush=True)
        for p in parts(n-1):
            if not (3<=len(p)<=k+3) or p[-1]+p[-2]<=2*k-2:continue
            T=spider(p);B=balls(T,k)
            if integer(n,B):continue
            sol=frac(n,B)
            if sol:
                print(k,p,sol,flush=True)
                sys.exit(0)
