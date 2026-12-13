"""Construct and directly check the odd-width blocks in note 12. Python 3, NetworkX."""
import sys
from pathlib import Path
from collections import Counter
from itertools import accumulate,combinations
from bisect import bisect_right
from random import Random
import networkx as nx
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'2026-12-12_全阶续推与反例约束'))
from verify_integer import jump

def diam_path(T):
    v=next(iter(T))
    for _ in range(2):
        a=v
        distances=nx.single_source_shortest_path_length(T,a)
        v=max(distances,key=distances.get)
    return nx.shortest_path(T,a,v)

def construct(T,R,P=None,statistics=None,critical=False,flip=False,reverse_long=False):
    if P is None:P=diam_path(T)
    assert len(P)>1 and T.degree(P[0])==T.degree(P[-1])==1
    assert len(set(R))==len(R)>1
    stats=Counter() if statistics is None else statistics
    W=[2*r+1 for r in R]
    U=T.copy()
    U.remove_edges_from(zip(P,P[1:]))
    tasks=[];F=[];offset=0;odd=not flip
    def ban(start,stop):
        for u in range(start,stop+1,2):
            F.append((u,min(u+1,stop)))
    for v in P:
        comp=nx.node_connected_component(U,v)
        L=[v] if len(comp)==1 else diam_path(U.subgraph(comp))
        d=len(L)-1
        if not (d%2 and d==len(comp)-1):
            ban(offset+1,offset+d)
            tasks.append((offset,offset+d,comp,None))
            stats['ordinary nonempty']+=d>0
            offset+=d+1
        elif odd:
            ban(offset,offset+d)
            tasks.append((offset,offset+d-1,comp,None))
            stats['short']+=1
            offset+=d
            odd=False
        else:
            if L.index(v)%2==0:L=L[::-1]
            a=L.index(v)
            assert a%2 and (d-a)%2==0
            if reverse_long:
                ban(offset+1,offset+d-a)
                ban(offset+d-a+2,offset+d)
            else:
                ban(offset+2,offset+a)
                ban(offset+a+2,offset+d+1)
            tasks.append((offset,offset+d+1,L,a))
            offset+=d+2
            odd=True
    if offset>sum(W):return None
    c=2 if 0 in R else 1
    lead=0
    if len(F)<=len(R)-c:
        order=jump(W,F,c=c)
    elif critical and len(F)==len(R)-1:
        from tight_order import tight
        slots={i for a,b in F for i in range(a,b+1)}
        order=tight(W,slots)
        if order is None and offset<sum(W):
            lead=1
            order=tight(W,{x+1 for x in slots})
            stats['left padding']+=1
        if order is None:return None
    else:return None
    end=list(accumulate(order))
    def owner(x):return bisect_right(end,x+lead)
    Y=[set() for _ in order]
    for l,h,V,a in tasks:
        i,j=owner(l),owner(h)
        if a is None:
            assert i==j
            Y[i].update(V)
        else:
            def local_owner(pos):
                return owner(h-pos if reverse_long else l+pos)
            first=local_owner(1)!=local_owner(0)
            split=local_owner(a+1)!=local_owner(a)
            stats['long: first={},natural={}'.format(int(first),int(split))]+=1
            if not split:Y[local_owner(h-l)].update(V)
            else:
                Y[local_owner(a)].update(V[:a+int(not first)])
                Y[local_owner(h-l)].update(V[a:])
    assert set().union(*Y)==set(T)
    centers={}
    for w,X in zip(order,Y):
        if not X:continue
        v=next(iter(X))
        for _ in range(2):
            a=v;dist=nx.single_source_shortest_path_length(T,a)
            v=max(X,key=dist.get)
        L=nx.shortest_path(T,a,v)
        assert len(L)<=w
        centers[w//2]=L[len(L)//2]
    assert set(centers)<=set(R)
    seen=set()
    for r,x in centers.items():
        seen.update(nx.single_source_shortest_path_length(T,x,cutoff=r))
    assert seen==set(T)
    return centers

def add_branch(T,u,n,rng):
    start=len(T)
    bare=rng.randrange(4)
    if bare:
        path=list(range(start,start+n))
        i=rng.randint(0,n)
        nx.add_path(T,path[:i]+[u]+path[i:])
    else:
        exist=[u]
        for v in range(start,start+n):
            T.add_edge(v,rng.choice(exist))
            exist.append(v)

if __name__=='__main__':
    rng=Random(134421)
    small=0;sample=0;stats=Counter()
    for n in range(2,13):
        for T in nx.nonisomorphic_trees(n):
            P=diam_path(T)
            e=n-len(P)
            k=max(2,(e+1)//2+2)
            while k*k<n:k+=1
            assert construct(T,range(k),P,stats) is not None
            small+=1
    for k in range(3,23):
        for trial in range(48):
            pos=trial%3==0
            R=list(range(1,k+1)) if pos else list(range(k))
            if trial%7==0:R[-1]+=rng.randint(1,3)
            E=2*k-(2 if pos else 4)-trial%2
            N=sum(2*r+1 for r in R)-E
            P=list(range(N))
            T=nx.path_graph(P)
            left=E
            while left>0:
                u=rng.randrange(1,N-1)
                n=rng.randint(1,min(10,left)) if trial%4 else 1
                add_branch(T,u,n,rng)
                left-=n
            assert construct(T,R,P,stats) is not None
            sample+=1
    print("12: unlabelled trees through 12 vertices:",small)
    print("12: full-width boundary cases, standard / positive / gapped tables:",sample)
    print("12: actual blocks by type:",dict(stats))
