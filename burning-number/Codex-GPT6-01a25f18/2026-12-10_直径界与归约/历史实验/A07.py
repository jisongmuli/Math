import networkx as nx
from math import isqrt
import random

def ds(tree):
    return {u:list(nx.single_source_shortest_path_length(tree,u).values()) for u in tree}

def check(tree):
    n=len(tree)
    k=isqrt(n-1)+1
    distances=[[0]*n for _ in range(n)]
    balls=[[0]*k for _ in range(n)]
    for u in tree:
        for v,d in nx.single_source_shortest_path_length(tree,u).items():
            distances[u][v]=d
        for r in range(k):
            balls[u][r]=sum(1<<v for v,d in enumerate(distances[u]) if d<=r)
    def covers(root,desc,ties):
        seq=sorted(range(n),key=lambda x:distances[root][x],reverse=True)
        from functools import lru_cache
        @lru_cache(None)
        def go(mask,r):
            if mask==0:return True
            if r<0:return False
            far=max(distances[root][v] for v in range(n) if (mask>>v)&1)
            for u in seq:
                h=distances[root][u]
                if h<far:break
                if not (mask>>u)&1:continue
                c=next(x for x in range(n) if distances[root][x]==max(0,h-r) and distances[root][x]+distances[x][u]==h)
                if go(mask & ~balls[c][r],r-1):return True
            return False
        return go((1<<n)-1,k-1)
    if not any(covers(root,True,True) for root in tree):
        print('All roots fail decreasing-radius deepest-first:',n,k,sorted(tree.edges()),flush=True)
        return False
    return True

for n in range(2,20):
    for tree in nx.nonisomorphic_trees(n):
        if not check(tree):quit()
    print('Complete',n,flush=True)
