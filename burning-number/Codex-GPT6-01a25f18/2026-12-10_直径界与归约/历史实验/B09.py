from random import Random
from math import isqrt
import networkx as nx
def inspect(t,k):
    n=len(t)
    ds=[list(nx.single_source_shortest_path_length(t,v).items()) for v in range(n)]
    if max(d for row in ds for _,d in row)>2*k:return False
    masks1=[sum(1<<v for v,d in row if d<=k-1) for row in ds]
    masks2=[sum(1<<v for v,d in row if d<=k-2) for row in ds]
    gap=n-max((a|b).bit_count() for a in masks1 for b in masks2)
    if gap>=k-1:
        print('Small-diameter two-ball obstruction',n,k,gap,sorted(t.edges()),flush=True)
        return True
    return False
for k in (3,4,5,6,7,8,9):
    n=k*k
    rng=Random(k+77)
    graphs=nx.nonisomorphic_trees(n) if n<=16 else (nx.from_prufer_sequence([rng.randrange(n) for _ in range(n-2)]) for j in range(10000))
    for t in graphs:
        if inspect(t,k):quit()
    print('Complete',k,flush=True)
