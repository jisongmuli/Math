import itertools
import networkx as nx
from functools import lru_cache
for n in range(4,14):
    for t in nx.nonisomorphic_trees(n):
        dist=[[0]*n for _ in range(n)]
        for v in t:
            for w,d in nx.single_source_shortest_path_length(t,v).items():dist[v][w]=d
        balls=[[sum(1<<w for w,d in enumerate(dist[v]) if d<=r) for v in range(n)] for r in range(6)]
        @lru_cache(None)
        def possible(todo, rs):
            if not todo:return True
            if not rs:return False
            r,*other=rs
            return any(possible(todo & ~b,tuple(other)) for b in balls[r])
        for m in (2,3,4):
            radii=tuple(itertools.combinations_with_replacement(range(6),m))
            groups={}
            for a in radii:
                if possible((1<<n)-1,a):
                    groups.setdefault(tuple(x%2 for x in a),[]).append(a)
            for choices in groups.values():
                for a,b in itertools.combinations(choices,2):
                    c=tuple((x+y)//2 for x,y in zip(a,b))
                    if not possible((1<<n)-1,c):
                        print('Midpoint counterexample',n,sorted(t.edges()),a,b,c)
                        quit()
    print('Complete',n,flush=True)
