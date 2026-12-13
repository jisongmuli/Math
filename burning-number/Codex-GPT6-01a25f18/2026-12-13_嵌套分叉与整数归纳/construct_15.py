"""Construct a cover for note 15. Vertices may have arbitrary NetworkX labels."""
import networkx as nx
from collections import Counter
from random import Random
from construct_blocks import diam_path,construct,add_branch

def cover(T,k,stats=None):
    assert len(T)<=k*k and k>=1
    if stats is None:stats=Counter()
    if len(T)==1:return {0:next(iter(T))}
    P=diam_path(T)
    assert len(T)-len(P)<=2*k-2
    def check(centers):
        assert all(0<=r<k for r in centers)
        seen=set()
        for r,c in centers.items():seen.update(nx.single_source_shortest_path_length(T,c,cutoff=r))
        assert seen==set(T)
        return centers
    if len(P)<=2*k-1:
        stats['single']+=1
        return check({k-1:P[len(P)//2]})
    R=list(range(k))
    outside=T.copy()
    outside.remove_nodes_from(P)
    C=max(nx.connected_components(outside),key=len,default=set())
    t=len(C)
    if t>=3:
        stats['peel']+=1
        paid=set(C);r=t//2 if t%2 else t//2-1
        low={};group=set(C)
        if t%2==0:
            leaf=next(v for v,d in T.subgraph(C).degree() if d==1)
            group.remove(leaf);low[0]=leaf
        elif t==3 and len(outside)>3:
            leaf=next(v for v in outside if v not in C and T.degree(v)==1)
            paid.add(leaf);low[0]=leaf
        Q=diam_path(T.subgraph(group));low[r]=Q[len(Q)//2]
        U=T.copy();U.remove_nodes_from(paid)
        R=[v for v in R if v not in low]
        more=construct(U,R,P) if len(R)>1 else {R[0]:P[len(P)//2]}
        assert more is not None
        return check({**low,**more})
    for flip in [False,True]:
        for reflect in [False,True]:
            out=construct(T,R,P,stats,critical=True,flip=flip,reverse_long=reflect)
            if out is not None:
                stats['succeeded: flip=%d reflect=%d'%(flip,reflect)]+=1
                return check(out)
    raise AssertionError((list(T.edges()),k))

if __name__=='__main__':
    stats=Counter()
    small=0
    for v in range(2,15):
        for T in nx.nonisomorphic_trees(v):
            k=2
            while k*k<v or 2*k-2<v-len(diam_path(T)):k+=1
            cover(T,k,stats);small+=1
    rng=Random(121315)
    n=0
    for k in range(3,25):
        for trial in range(38):
            E=2*k-2-trial%2
            N=k*k-E
            T=nx.path_graph(N)
            left=E
            while left:
                t=rng.randint(1,min(left,2 if trial%3 else 12))
                i=rng.randrange(1,N-1)
                add_branch(T,i,t,rng)
                left-=t
            cover(T,k,stats)
            n+=1
    # Trigger a maximal run of forbidden cuts in the initial allocation.
    cases=[(4,10,[(6,1),(5,2),(5,2),(4,1)]),(3,5,[(2,2),(2,1)]),
           (4,10,[(3,1),(3,2),(4,2),(4,1)])]
    for k,N,A in cases:
        T=nx.path_graph(N)
        for u,ell in A:
            start=len(T);nx.add_path(T,[u]+list(range(start,start+ell)))
        cover(T,k,stats)
    print('15: unlabelled trees through order 14 with admissible k:',small)
    print('15: generated boundary inputs / additional special cases:',n,len(cases))
    print('15: counters (block occurrences include abandoned first attempts):',dict(stats))
