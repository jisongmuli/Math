from random import Random
import itertools
import math
import networkx as nx

def can_reduce(tree, levels=2):
    n=len(tree)
    R=math.isqrt(n-1)
    allowed=[(R+1-t)**2 for t in range(1,levels+1)]
    leaves=sum(len(tree[v])==1 for v in tree)
    if n-leaves<=allowed[0]:return True
    full=(1<<n)-1
    dist=[[0]*n for _ in tree]
    for v in tree:
        for u,d in nx.single_source_shortest_path_length(tree,v).items():dist[v][u]=d
    sides=[]
    for u,v in tree.edges():
        A=sum(1<<x for x in tree if dist[u][x]<dist[v][x])
        sides.extend([(u,v,A),(v,u,full^A)])
    for (u,_,A),(v,_,B) in itertools.combinations(sides,2):
        if A&B:continue
        Q=full^A^B
        if Q.bit_count()<n-allowed[0]:continue
        xs=[x for x in tree if Q&(1<<x)]
        if all(max(dist[u][x],dist[v][x])+min(R,dist[u][x],dist[v][x])<=2*R+2 for x in xs) and max(dist[x][y] for x in xs for y in xs)<=2*R:return True
    ball=[set(sum(1<<v for v in tree if dist[c][v]<=r) for c in tree) for r in range(R,R-levels,-1)]
    unions={0}
    for masks, cap in zip(ball,allowed):
        unions={a|b for a in unions for b in masks}
        for cover in unions:
            unseen=full^cover
            if not unseen or sum(1 for _,_,side in sides if side & unseen == 0)>=n-cap:
                return True
    return False

for n in range(9,27):
    rng=Random(n+412)
    candidates=nx.nonisomorphic_trees(n) if n<=17 else (nx.from_prufer_sequence([rng.randrange(n) for _ in range(n-2)]) for _ in range(5000))
    for t in candidates:
        if sum(len(t[v])>=3 for v in t)>=3 and not can_reduce(t,2):
            print('No 1- or 2-ball connected remainder and no shortcut',n,sorted(t.edges()),flush=True)
            quit()
    print('Complete',n,flush=True)
