"""Independent finite checks of 03 and 04. No claim about arbitrary graphs."""
from itertools import combinations, product
from random import Random
import networkx as nx
rng=Random(412)
def distances(G):
    return dict(nx.all_pairs_shortest_path_length(G))

def check_heights(tests=3500):
    for _ in range(tests):
        m=rng.randint(2,5)
        r=rng.randint(0,5)
        ids=range(m)
        pairs=list(combinations(ids,2))
        E=[rng.randrange(10) for i in ids]
        N={p:rng.randint(0,2*r+1) for p in pairs}
        lo=[max([0]+[n-E[i+j-u] for (i,j),n in N.items() if u in (i,j)]) for u in ids]
        theory=(all(lo[u]<=E[u] for u in ids) and
            all(max(n,lo[i]+lo[j])<=2*r and all(2*lo[u]+n<=4*r for u in ids if u!=i and u!=j)
                for (i,j),n in N.items()))
        brute=any(all(n<=a[i]+a[j]<=2*r for (i,j),n in N.items())
                    for a in product(*(range(min(x,2*r)+1) for x in E)))
        assert brute==theory,(r,N,E,lo)
    print("height equivalence",tests)

def safe(G,d,P,H,r,h):
    # Check actual two-ball coverage using either possible allocation of the
    # two diameter endpoints, independently of the three/four-point templates.
    points=[(v,0) for v in G]+[(v,n) for v,n in h.items() if n>0]
    def dist(i,j):
        return 0 if i==j else d[i[0]][j[0]]+i[1]+j[1]
    a=max(points,key=lambda i:dist(i,(0,0)))
    b=max(points,key=lambda i:dist(i,a))
    return any(all(dist(v,a)<=2*s or dist(v,b)<=2*t for v in points)
               for s,t in [(r,H),(H,r)])

def dangerous(G,d,P,H,r):
    # All legal heights are dominated by one of these profiles.
    for i in P:
        for v in range(r+1):
            h={p:(2*r-v if i==p else v) for p in P}
            if not safe(G,d,P,H,r,h):return True
    return False

def predicted(G,d,P,H):
    far=[{a,b} for a,b in combinations(P,2) if d[a][b]>=3]
    if len(far)<2:return []
    y,=set.intersection(*far)
    S=2*H+1
    p=max(P,key=lambda p:d[y][p])
    D=d[y][p]
    z=max(G,key=lambda z:d[y][z]+d[p][z])
    if d[y][z]+d[p][z]<=S:return []
    assert d[y][z]+d[p][z]<=S+2
    R=d[y][z]-1
    if not 0<=R<=H-2:return []
    lower=H
    for a in P:
        for b in P:
            if len({a,b,y})!=3:continue
            A,S1,S2=S-d[a][z],S-d[a][y],S-d[b][y]
            if A<=R:
                lower=min(lower,max((A+1)//2,(S1+1)//2,(S2+1)//2,(S2+2*A+3)//4))
                A2=S-d[b][z]
                if A2<=R:
                    lower=min(lower,max((A+A2+1)//2,(S1+1)//2,(S1+2*A2+3)//4))
    return list(range(lower,R+1))

def cases():
    # Includes all branch-position variants of the three-port example.
    for H in range(3,15):
        S=2*H+1
        for D in range(2,S-2):
            h=S-D-2
            for j in range(1,D):
                G=nx.path_graph(D+1)
                G.add_edges_from([(0,D+1),(0,D+2)])
                nx.add_path(G,[j]+list(range(D+3,S+1)))
                yield G,(D,D+1,D+2),H
    for _ in range(1400):
        H=rng.randrange(2,10)
        G=nx.from_prufer_sequence([rng.randrange(2*H+2) for i in range(2*H)])
        yield G,tuple(rng.sample(list(G),rng.randint(2,min(len(G),6)))),H

def check():
    good=nonempty=total=0
    example=None
    for G,P,H in cases():
        total+=1
        d=distances(G)
        if dangerous(G,d,P,H,H-1):continue
        good+=1
        actual=[r for r in range(H-1) if dangerous(G,d,P,H,r)]
        calc=predicted(G,d,P,H)
        assert actual==calc,(list(G.edges()),P,H,actual,calc)
        if actual:
            nonempty+=1
            assert not safe(G,d,P,H,actual[-1],dict.fromkeys(P,actual[-1]))
            if example is None or len(example[-1])<len(actual):
                example=(H,P,list(G.edges()),actual)
    print("tests, safe highest, lower obstruction",total,good,nonempty)
    print("longest example",example)
    print("PASS")
if __name__=='__main__':
    check_heights()
    check()
