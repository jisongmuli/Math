import functools
import itertools
import math
import random
import networkx as nx

def burning(tree):
    n=len(tree)
    neighbors=[list(tree.adj[v]) for v in range(n)]
    parents=[0]*n
    order=[0]
    for x in order:
        for y in neighbors[x]:
            if x==0 or y!=parents[x]:
                parents[y]=x
                order.append(y)
    # Reverse BFS ensures the next uncovered vertex has maximum root depth.
    bit=[0]*n
    for i,v in enumerate(order): bit[v]=1<<i
    hi=math.isqrt(n-1)+1
    maxr=hi
    neighborhoods=[[bit[v]] for v in range(n)]
    for r in range(1,maxr+1):
        for v in range(n):
            b=neighborhoods[v][-1]
            for y in neighbors[v]:
                b |= neighborhoods[y][r-1]
            neighborhoods[v].append(b)
    covers=[]
    for u in order:
        x=u
        row=[]
        for r in range(maxr+1):
            row.append(neighborhoods[x][r])
            x=parents[x]
        covers.append(row)
    @functools.cache
    def exact(todo,mask):
        if not todo: return True
        if not mask: return False
        row=covers[todo.bit_length()-1]
        choices=mask
        while choices:
            lowest=choices & -choices
            if exact(todo & ~row[lowest.bit_length()-1], mask ^ lowest): return True
            choices ^= lowest
        return False
    k=1
    while k<=hi+1 and not exact((1<<n)-1,(1<<k)-1):
        k+=1
    return k

def arms(tree,v):
    output=[]
    for first in list(tree[v]):
        old, current = v, first
        while len(tree[current])==2:
            new=next(w for w in tree[current] if w!=old)
            old,current=current,new
        if len(tree[current])==1: output.append((first,current))
    return output



def examine(H):
    n=len(H)
    leaves=[v for v in H if len(H[v])==1]
    H.add_edge(0,n)
    H.remove_edge(0,n)
    results={}
    for v in H:
        if v==n: continue
        H.add_edge(v,n)
        results[v]=burning(H)
        H.remove_edge(v,n)
    H.remove_node(n)
    maxleaf=max(results[v] for v in leaves)
    maxall=max(results.values())
    if maxall>maxleaf:
        print('Appending a single vertex internally can be strictly harder than at every leaf',n,sorted(H.edges()),results,flush=True)
        return False
    return True

for n in tuple(range(2,21)) + (24,25,27,32,34,38,42,48,56,63):
    if n<=16:
        cases=nx.nonisomorphic_trees(n)
    else:
        rng=random.Random(188+n)
        cases=(nx.from_prufer_sequence([rng.randrange(n) for _ in range(n-2)]) for i in range(7000))
    count=0
    for tree in cases:
        if not examine(tree): quit()
        count+=1
    print('No obstruction at order',n,'among',count,'tested trees.',flush=True)
