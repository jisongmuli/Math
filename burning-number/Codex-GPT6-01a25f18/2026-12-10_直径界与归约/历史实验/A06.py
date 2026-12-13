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


def examine(tree):
    b=burning(tree)
    lower=[]
    leaves=[v for v in tree if len(tree[v])==1]
    for v in list(tree):
        if len(tree[v])<3: continue
        for first,old_tip in arms(tree,v):
            for tip in leaves:
                if tip==old_tip: continue
                tree.remove_edge(v,first)
                tree.add_edge(tip,first)
                candidate=burning(tree)
                tree.remove_edge(tip,first)
                tree.add_edge(v,first)
                if candidate>=b:
                    return True
                lower.append((v, tip, first, candidate))
    if not lower: return True
    print('All possible arm grafts reduce the burning number.', len(tree), b, sorted(tree.edges()),lower,flush=True)
    return False

def candidates(n,seed,limit):
    rng=random.Random(seed)
    for _ in range(limit):
        hubs=rng.randint(2,min(9,n//4))
        graph=nx.from_prufer_sequence([rng.randrange(hubs) for _ in range(hubs-2)])
        current=hubs
        for v in range(hubs):
            count=max(3-len(graph[v]),0)+rng.randrange(2)
            for j in range(count):
                graph.add_edge(v,current)
                current+=1
        if current>n: continue
        edges=list(graph.edges())
        choices = [edge for edge in edges if len(graph[edge[0]])==1 or len(graph[edge[1]])==1]
        degrees = [0]*len(edges)
        for _ in range(n-current):
            idx=rng.randrange(len(edges))
            if rng.random()<.65: idx=edges.index(rng.choice(choices))
            degrees[idx]+=1
        for (u,v),internal in zip(edges,degrees):
            if internal==0: continue
            graph.remove_edge(u,v)
            for _ in range(internal):
                graph.add_edge(u,current)
                u,current=current,current+1
            graph.add_edge(u,v)
        yield graph

tested=0
for n in (18,19,20,21,22,23,24,25,28,30,33,35,36,43,47,49,59,63,64):
    for tree in candidates(n,444+n,4000):
        if not examine(tree): quit()
        tested+=1
    print('Weighted skeleton pass',n,'total',tested,flush=True)
