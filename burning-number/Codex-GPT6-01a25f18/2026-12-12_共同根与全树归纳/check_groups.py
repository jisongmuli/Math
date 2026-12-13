"""Independent checks for the local estimates in 06; use real tree distances."""
import networkx as nx
from collections import Counter
from random import Random
rng=Random(606)
def family():
    for k in range(4,10):
        L=k+1
        for G in nx.nonisomorphic_trees(L+1):
            for o in G:
                yield k,G,o
    for _ in range(350):
        k=rng.randint(10,45)
        n=rng.randint(2,k+2)
        G=nx.path_graph(n)
        for i in range(n//2,n-1):
            if rng.random()<0.25:
                G.remove_edge(i,i+1)
                G.add_edge(rng.randrange(i+1),i+1)
        yield k,G,rng.randrange(n)
def check():
    cases=Counter()
    for k,G,o in family():
        d=dict(nx.all_pairs_shortest_path_length(G))
        L=k+1
        b=max(d[o],key=d[o].get)
        H=d[o][b]
        path=nx.shortest_path(G,o,b)
        cases['rooted']+=1
        for j in range(1,(k-1)//2+1):
            r=k-j
            center=path[max(0,H-r)]
            assert max(d[center].values())<=r
            # The highest allowed primary height minimizes the guaranteed prefix.
            P=min(r,2*r-H)
            X=[v for v in G if d[o][v]>P]
            diameter=max((d[u][v] for u in X for v in X),default=0)
            assert diameter<=2*j+1
            cases['radius']+=1
            if j==1:
                assert any(sum(d[u][v]>1 for v in X)<=1 for u in G)
                if len(X)>=4:cases['four']+=1
    print('PASS',dict(cases))
if __name__=='__main__':check()
