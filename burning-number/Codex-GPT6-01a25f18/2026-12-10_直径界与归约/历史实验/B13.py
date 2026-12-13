from collections import deque
from math import isqrt
from random import Random
import networkx as nx

def forest_guard(order, children, depth, allowed, d0, d1):
    remaining=set(allowed)
    chosen=[]
    for curr in range(d0,d1+1):
        if not remaining: break
        sizes={}
        for v in reversed(order):
            if v in remaining:
                sizes[v]=1+sum(sizes.get(w,0) for w in children[v])
        root_set=[v for v in remaining if depth[v]==curr]
        assert root_set and len(remaining) < (d1-curr+1)*(d1-curr+2)
        a=max(root_set,key=lambda v: sizes[v])
        chosen.append(a)
        stack=[a]
        while stack:
            v=stack.pop()
            if v in remaining:
                remaining.remove(v)
                stack.extend(children[v])
        remaining.difference_update(root_set)
    assert not remaining
    return chosen

def prove(T,k):
    radius=nx.radius(T)
    if radius<k:return 'radius'
    assert radius==k
    c=nx.center(T)[0]
    order=[c]
    children={v:[] for v in T}
    depth={c:0}; parent={c:c}; label={c:c}
    for v in order:
        for w in T[v]:
            if w==parent[v]:continue
            depth[w]=depth[v]+1
            parent[w]=v
            label[w]=w if v==c else label[v]
            children[v].append(w)
            order.append(w)
    last=[v for v in T if depth[v]==k]
    N=set()
    for v in last:
        while depth[v]>=2:
            N.add(v)
            v=parent[v]
    if len(N)<k*(k-1):
        pivot=c
        origins=forest_guard(order,children,depth,N,2,k)
        route='center'
    else:
        d=len(children[c])
        pivot=max(children[c],key=lambda x:sum(label[v]==x and depth[v]<k for v in N))
        target=set()
        for v in T:
            if depth.get(v)!=k-1 or label[v]==pivot:continue
            while depth[v]>=2:
                target.add(v)
                v=parent[v]
        assert len(target)<(k-2)*(k-1)
        origins=forest_guard(order,children,depth,target,2,k-1)
        route='shift'
    schedule=[(pivot,k-1)]+[(v,k-depth[v]) for v in origins]
    assert len(set(r for v,r in schedule))==len(schedule)
    burned=set()
    for v,r in schedule:burned.update(nx.single_source_shortest_path_length(T,v,cutoff=r))
    assert len(burned)==len(T), (k,route,len(T),len(burned))
    return route

def make_heavy(k, variant):
    # Keep k full-depth stems but make some share a depth-one attachment.
    # These trees exercise the second part of the proof rather than the easy case.
    T=nx.Graph()
    T.add_node(0)
    root_offsets=[0,0] if variant==0 else [0,0,0]
    group=[]
    for _ in range(len(root_offsets)):
        x=len(T);T.add_edge(0,x);group.append(x)
    for j in range(k):
        root=group[j%len(group)]
        for _ in range(k-1):
            x=len(T); T.add_edge(root,x);root=x
    return T

counts={'radius':0,'center':0,'shift':0}
for k in range(3,35):
    rng=Random(123+k)
    for variant in (0,1):
        g=make_heavy(k,variant)
        if len(g)<=k*k:
            counts[prove(g,k)]+=1
    for sample in range(45):
        n=rng.randint(2*k,k*k)
        g=nx.Graph()
        g.add_node(0)
        possible=[0]
        depth={0:0}
        for x in range(1,n):
            y=rng.choice(possible)
            depth[x]=depth[y]+1
            g.add_edge(x,y)
            if depth[x]<k:possible.append(x)
        counts[prove(g,k)]+=1
print('Constructive covers verified:',counts)
