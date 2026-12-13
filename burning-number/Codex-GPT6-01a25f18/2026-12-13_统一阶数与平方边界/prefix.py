"""Rooted cover scores and the two-ended prefix experiment, integer arithmetic."""
from functools import cache
from math import factorial
from itertools import permutations
import networkx as nx

def tree_code(t, root, par=-1):
    return tuple(sorted(tree_code(t,j,root) for j in t[root] if j!=par))
@cache
def submasks(s):
    m=s
    ans=[]
    while m:
        ans.append(m)
        m=(m-1)&s
    return tuple(ans+[0])
@cache
def score(t,s):
    if not t: return s.bit_length()-1
    a,b=t[:-1],t[-1]
    opt=-10000
    for u in submasks(s):
        x,y=score(a,s^u),score(b,u)-1
        opt=max(opt, max(x,y) if x+y>=-1 else min(x,y))
    return opt

def partial(d,z,j):
    if d<=j+1:return d
    return max(j+1,2*j+1-z)

def costs(t,k,mode=partial):
    full=(1<<k)-1
    if score(t,full)<0: raise ValueError((t,k))
    for s in range(full):
        d=-score(t,s)
        if d<=0:continue
        weight=factorial(s.bit_count())*factorial(k-1-s.bit_count())
        width=sum(2*i+1 for i in range(k) if s>>i&1)
        for j in range(k):
            if s>>j&1:continue
            z=score(t,s|1<<j)
            if z>=0:yield s,j,width,mode(d,z,j),weight,d,z

def ex(t,k):
    return sum((u+v)*w for s,j,u,v,w,d,z in costs(t,k))
def scan(k,lim):
    for n in range(2,lim+1):
        ts={tree_code(T,i) for T in nx.nonisomorphic_trees(n) for i in T}
        a=max((ex(t,k)-n*factorial(k),t) for t in ts)
        print(k,n,len(ts),a[0],a[1] if a[0]>0 else '',flush=True)
        if a[0]>0:break
if __name__=='__main__':
    import sys
    for k in map(int,sys.argv[1:]):
        scan(k,min(k*k-1,13))
        score.cache_clear()
