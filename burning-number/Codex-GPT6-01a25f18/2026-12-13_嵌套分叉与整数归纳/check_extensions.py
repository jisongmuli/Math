"""Cross-check notes 06,07,08 with integer search. Only dependency: NetworkX."""
from itertools import combinations,product
from functools import lru_cache
import networkx as nx

def full(t,radii):
    pts=list(t)
    S=tuple(sorted(radii,reverse=True))
    ds=dict(nx.all_pairs_shortest_path_length(t))
    balls=[{sum((1<<i) for i,v in enumerate(pts) if ds[u][v]<=r) for u in pts} for r in S]
    @lru_cache(None)
    def solve(i,uncovered):
        if not uncovered:return True
        if i>=len(S):return False
        return any(solve(i+1,uncovered&~b) for b in balls[i])
    return solve(0,(1<<len(t))-1)

def criterion(t,S,a):
    """Use only the original tree and the pair inequalities of note 07."""
    D=dict(nx.all_pairs_shortest_path_length(t))
    m=len(S)
    for x in t:
        vertices=[(v,0) for v in t if v!=x]+[(v,l) for v,l in a.items() if l>0]
        Y=[[] for _ in S]
        def place(j):
            if j==len(vertices):return True
            v,l=vertices[j]
            for i in range(m):
                if l and not Y[i]:continue
                if all(D[u][v]+p+l<=2*S[i] for u,p in Y[i]):
                    Y[i].append((v,l))
                    if place(j+1):return True
                    Y[i].pop()
            return False
        if place(0):return True
    return False

def extend(t,a):
    g=t.copy()
    k=max(t)+1
    for u,d in a.items():
        if d:
            nx.add_path(g,[u]+list(range(k,k+d)))
            k+=d
    return g

def verify_07():
    bad=vectors=yes=two=0
    for n in range(4,11):
        for t in nx.nonisomorphic_trees(n):
            for S in [(1,),(2,),(1,2),(1,3),(2,2)]:
                if full(t,S):continue
                bad+=1
                V=list(t)
                ports=[{}]+[{v:r} for v in V for r in (1,2,3)]+[{v:1,w:1} for v,w in combinations(V,2)]
                for a in ports:
                    check=full(extend(t,a),S+(0,))
                    assert criterion(t,S,a)==check,(list(t.edges()),S,a)
                    vectors+=1
                    yes+=check
                    two+=len(a)==2 and check
    print('07 exact extension: positive-deficient inputs, vectors, feasible, feasible with two tips:',bad,vectors,yes,two)

def verify_08():
    c=hits=0
    # Check the stronger local statement where the original tree fails
    # but just this particular merged tree succeeds.
    for n in range(2,9):
        for u in nx.nonisomorphic_trees(n):
            for v in u:
                for a,b in [(1,1),(2,1),(2,2),(3,1),(3,2),(3,3),(4,2),(4,3),(4,4)]:
                    g=extend(u,{v:a})
                    g=extend(g,{v:b})
                    merged=extend(u,{v:a+b})
                    for S in [(0,1,2),(0,1,3),(1,2),(1,3),(0,2,3),(0,1,1,2),(0,2,2)]:
                        if sum(2*i+1 for i in S)<len(g):continue
                        c+=1
                        if full(g,S) or not full(merged,S):continue
                        hits+=1
                        ok=False
                        for take in product((0,1),repeat=len(S)):
                            if any(t and not r for t,r in zip(take,S)):continue
                            I=[2*r+1 for t,r in zip(take,S) if t]
                            W=sum(I)
                            if not a<W<=a+b:continue
                            if any(W-a<=sum(t*w for t,w in zip(mask,I))<=b for mask in product((0,1),repeat=len(I))):continue
                            if full(u,[r for t,r in zip(take,S) if not t]):
                                ok=True
                                break
                        assert ok,(list(u.edges()),a,b,S)
    print('08 double arms: cases, nonvacuous local witnesses:',c,hits)

def verify_06():
    c=0
    for m in range(3,301):
        R=m**3
        K=(m*m-2)//2+m-2
        assert (m-1)*K-(m-1)*(m-2)//2+m*(m+1)//2+1<=R+2
        for t in range(2,m):
            q=m-t
            s=R-m+2
            for z in (0,1):
                for sigma in [q*(q+1)//2,q*(2*m-5)-q*(q-1)//2]:
                    n=(t+1)*R+sigma+q*t+t+q*(q+1)//2+z
                    J=n-1-(t+1)*s
                    W=2*sigma+q+z
                    assert W<=R+1 and 2*J<=s
                    assert J<=m*m-2+q*(2*m-3-q)<=2*m*m-3*m
                    H=2*R+W+1
                    assert (t+1)*H-2*(n-1)>=2+(t-1)*(q*q-1+z)>0
                    c+=1
    print('06 arithmetic boundary substitutions m=3..300:',c)

if __name__=='__main__':
    verify_06()
    verify_07()
    verify_08()
