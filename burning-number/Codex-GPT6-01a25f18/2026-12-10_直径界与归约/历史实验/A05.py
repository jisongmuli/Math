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
    leaves=[v for v in tree if len(tree[v])==1]
    for v in list(tree):
        if len(tree[v])<3: continue
        visited=set()
        for first,old_tip in arms(tree,v):
            length=nx.shortest_path_length(tree,v,old_tip)
            if length in visited: continue
            visited.add(length)
            results=[]
            for tip in leaves:
                if tip==old_tip: continue
                tree.remove_edge(v,first)
                tree.add_edge(tip,first)
                candidate=burning(tree)
                tree.remove_edge(tip,first)
                tree.add_edge(v,first)
                results.append((tip,candidate))
            if all(candidate<b for tip,candidate in results):
                print('This arm cannot be transferred without reducing the burning number.', len(tree), b, sorted(tree.edges()),(v,first,old_tip),results,flush=True)
                return False
    return True

for n in (9,13,14,15,16,17,21,22,23,24,25,33,34,35,36):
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
