"""Construct the actual new balls of note 11 and check distances on the original tree."""
from collections import deque
from itertools import product
from random import Random
import networkx as nx

def arms(g,u,lengths):
    start=len(g)
    made=[]
    for ell in lengths:
        a=list(range(start,start+ell))
        if a:nx.add_path(g,[u]+a)
        made+=a
        start+=ell
    return made

def exact_layout(g,B):
    dist=dict(nx.all_pairs_shortest_path_length(g))
    masks={r:sorted({sum(1<<j for j in g if dist[i][j]<=r):i for i in g}.items(),reverse=True) for r in B}
    def solve(i,need):
        if not need:return []
        if i<0:return None
        for mask,x in masks[B[i]]:
            z=solve(i-1,need&~mask)
            if z is not None:return [(B[i],x)]+z
        return None
    return solve(len(B)-1,(1<<len(g))-1)

def center(g,target,R):
    a=next(iter(target))
    for _ in range(2):
        d=nx.single_source_shortest_path_length(g,a)
        b=max(target,key=d.get)
        a,b=b,a
    path=nx.shortest_path(g,a,b)
    assert len(path)<=2*R+1
    return path[len(path)//2]

def check(core,fibres,B,s,path=False):
    v=core.copy()
    g=core.copy()
    tasks=[]
    for u,ls in fibres.items():
        made=arms(g,u,ls)
        h=max(ls)
        d=sum(sorted(ls,reverse=True)[:2])
        j=max(0,h-s)
        t=max(0,(d+1)//2-s)
        cost=j+sum(2*r+1 for r in B if r<t)
        added=arms(v,u,[cost])
        tasks.append((u,made,t,added[j-1:] if j else [u]))
    if path:
        endpoints=[x for x in v if v.degree(x)==1]
        assert len(endpoints)==2
        pts=nx.shortest_path(v,*endpoints)
        layout=[]
        start=0
        for r in B:
            layout.append((r,pts[start+r]))
            start+=2*r+1
        assert start==len(pts)==len(v)
    else:
        layout=exact_layout(v,B)
    if layout is None:return None
    owners={x:[] for x in v}
    for i,(r,c) in enumerate(layout):
        for x in nx.single_source_shortest_path_length(v,c,cutoff=r):owners[x].append(i)
    assert all(owners.values())
    targets=[set() for q in layout]
    for u in core: targets[owners[u][0]].add(u)
    skips=0
    for u,made,t,possible in tasks:
        i=next(i for x in possible for i in owners[x] if layout[i][0]>=t)
        if all(layout[i0][0]<t for i0 in owners[possible[0]]):skips+=1
        targets[i].update(made)
    seen=set()
    for (r,_),target in zip(layout,targets):
        if not target:continue
        c=center(g,target,r+s)
        seen.update(nx.single_source_shortest_path_length(g,c,cutoff=r+s))
    assert len(seen)==len(g)
    return len(v),len(g),skips

if __name__=='__main__':
    rng=Random(38488)
    n=hard=0
    for _ in range(700):
        N=rng.randint(2,7)
        U=nx.Graph()
        for i in range(1,N):U.add_edge(i,rng.randrange(i))
        f={u:[rng.randint(1,4) for j in range(rng.randint(2,5))] for u in rng.sample(range(N),rng.randint(1,min(N,3)))}
        B=rng.choice([(0,1,2),(0,1,2,3),(1,3,4),(0,2,2,3)])
        res=check(U,f,B,rng.randint(0,2))
        if res:
            n+=1
            hard+=res[2]
    print("11: constructed and checked lifts / ports needing a later witness:",n,hard)
    for q in [1,2,5,10]:
        N=56*q*q-4*q
        f={0:[4*q]*(5*q+1),N-1:[4*q]*(6*q)}
        V,T,skips=check(nx.path_graph(N),f,tuple(range(8*q)),2*q,True)
        assert V==(8*q)**2 and T==(10*q)**2
        print("k =",10*q,"auxiliary =",V,"real =",T,"smallest used radius =",2*q,"later witnesses =",skips)
