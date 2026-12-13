import functools
import itertools
import math
import networkx as nx

def examine(tree):
    n=len(tree)
    k=math.isqrt(n-1)+1
    R=k-1
    s=n-R**2
    if s<=sum(1 for v in tree if len(tree[v])==1):
        return True
    full=(1<<n)-1
    dist=[[0]*n for _ in tree]
    for v in tree:
        for u,d in nx.single_source_shortest_path_length(tree,v).items():dist[v][u]=d
    edges=list(tree.edges())
    sides=[]
    for u,v in edges:
        vertices=[x for x in tree if dist[u][x]<dist[v][x]]
        A=sum(1<<x for x in vertices)
        sides.extend([(u,v,A),(v,u,full^A)])
    # A connected remainder must contain the hull of uncovered vertices.
    for c in tree:
        U=sum(1<<v for v in tree if dist[c][v]>R)
        if not U or sum(1 for _,_,side in sides if side & U == 0)>=s:
            return True
    # Replace the region between two exterior gates by an edge.
    for (u,_,A),(v,_,B) in itertools.combinations(sides,2):
        if A & B: continue
        Q=full ^ A ^ B
        if Q.bit_count()<s:continue
        xs=[x for x in tree if Q&(1<<x)]
        if any(max(dist[u][x],dist[v][x])+min(R,dist[u][x],dist[v][x])>2*R+2 for x in xs):
            continue
        if max(dist[x][y] for x in xs for y in xs)<=2*R:return True
    if any(maximal>R for maximal in nx_maximal_paths(tree)):
        return True
    # A radius may grow by one after contracting all chosen edges if every short
    # original geodesic contains at most two contracted edges.
    constraints=set()
    for u in tree:
        for v in range(u+1,n):
            if not 3<=dist[u][v]<=2*R+1:continue
            path=[j for j,(a,b) in enumerate(edges)
                   if min(dist[u][a]+dist[v][b],dist[u][b]+dist[v][a])+1==dist[u][v]]
            for triple in itertools.combinations(path,3):
                constraints.add(sum(1<<j for j in triple))
    for chosen in itertools.combinations(range(n-1),s):
        F=sum(1<<j for j in chosen)
        if not any(F&q==q for q in constraints):return True
    print('Obstruction to the three reductions:', n, R, s, sorted(tree.edges()),flush=True)
    return False


def nx_maximal_paths(T):
    for v in T:
        if len(T[v])==2: continue
        for u in T[v]:
            length=1
            prev=v
            while len(T[u])==2:
                other=next(a for a in T[u] if a!=prev)
                prev,u=u,other
                length+=1
            yield length

for n in range(4,18):
    for t in nx.nonisomorphic_trees(n):
        if not examine(t):quit()
    print('Verified',n,flush=True)
