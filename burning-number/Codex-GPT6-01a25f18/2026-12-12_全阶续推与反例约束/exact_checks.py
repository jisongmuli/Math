"""Exact construction checks for notes 01, 02 and 03. No floating-point solvers."""
from itertools import permutations, product, accumulate
from collections import defaultdict, deque
import networkx as nx

def corridor(seq, bends):
    n=len(seq)
    a=seq+(0,)
    groups=defaultdict(list)
    for s,j in enumerate(seq):
        if s in bends:
            p=next(p for p in range(s+1,n+1) if p not in bends and a[p]<j)
            groups[p].append(s)
    assign=list(a)
    intervals={}
    for p,ss in groups.items():
        lower=a[p]
        for s in sorted(ss,key=lambda x:a[x]):
            assign[s]=lower
            intervals[s]=(set(range(lower+1,a[s]+1)),p)
            lower=a[s]
        assign[p]=lower
    assert sorted(assign)==sorted(a)
    for p in range(n+1):
        parts=[I for s,(I,z) in intervals.items() if s<p<=z]
        G=sum(map(len,parts))
        assert len(set().union(*parts))==G
        if p not in bends:
            assert G<=assign[p]
            assert sum(len(I) for s,(I,z) in intervals.items() if z==p)==assign[p]-a[p]

def gap(k):
    M=2*k-1
    leaves=set(range(3,M-3,2))|{M-1,M}|set(range(M+3,2*M-5,2))|{2*M-3}
    assert len(leaves)==2*k-4 and max(leaves)<k*k-1
    forbid=leaves|{x+1 for x in leaves}
    W=set(range(1,M+1,2))
    rem=sorted(W-{1,3,M-2,M})
    A=[1,1,M,M]+rem
    B=[M-2,M-2,3,3]+rem
    assert sorted(A+B)==sorted(list(W)*2)
    for P in [A,B]:
        assert sum(P)==k*k and not set(accumulate(P))&forbid
    assert W-forbid=={1,M-2}
    for first in W-forbid:
        assert {w for w in W if first+w not in forbid}=={first}

def schedules(k):
    m=k//2
    t=m if k%2 else m-1
    if k%4 in [1,2]:t-=1
    def X(a):return 2*a-1+k%2
    starts=[sign*X(r) for r in range(1,t+1) for sign in [-1,1]]
    rows={s:[s] for s in starts}
    L=len(starts)
    right=sorted(set(d for d in range(-k+1,k) if d%2==0 and d!=0))
    n=max(L,len(right))
    edges=defaultdict(deque)
    dl=[m-1]*n
    dr=[m-1]*n
    def edge(i,j,mark):
        edges[i,j].append(mark)
        dl[i]-=1
        dr[j]-=1
    for i,s in enumerate(starts):
        r=(abs(s)+1)//2
        for a in range(1,m+1):
            if a==r:continue
            y=X(a)*(1 if r+a<=m else -1)*(1 if s>0 else -1)
            edge(i,right.index(s+y),y)
    assert min(dr)>=0 and min(dl)>=0
    for i in range(n):
        while dl[i]:
            j=next(j for j,v in enumerate(dr) if v)
            edge(i,j,None)
    left=set(range(n))
    for step in range(m-1):
        G=nx.Graph()
        G.add_edges_from((i,n+j) for (i,j),marks in edges.items() if marks)
        mate=nx.algorithms.bipartite.hopcroft_karp_matching(G,top_nodes=left)
        assert len(mate)==2*n
        for i in range(n):
            y=edges[i,mate[i]-n].popleft()
            if i<L:
                assert y
                rows[starts[i]].extend([y,-y])
    taken=set()
    for s,row in rows.items():
        row+=([0] if k%2 else [])+[-s]
        widths=[k+x for x in row]
        assert sorted(widths)==list(range(1,2*k,2))
        cuts=set(accumulate(widths[:-1]))
        assert len(cuts)==k-1 and not(taken&cuts)
        taken.update(cuts)
    assert len(rows)==k-[2,3,4,1][k%4]
    return {s:[k+x for x in row] for s,row in rows.items()}

if __name__=='__main__':
    count=0
    for n in range(1,7):
        for seq in permutations(range(1,n+1)):
            for pattern in product([0,1],repeat=n):
                corridor(seq,{i for i,x in enumerate(pattern) if x})
                count+=1
    print('01: order and interval checks,',count,'instances, passed')
    for k in range(4,501):gap(k)
    print('02: k=4..500, two fractional schedules and forced repetition, passed')
    for k in range(3,81):
        rows=schedules(k)
        if k==12:print('03: example, k=12, widths per row:',*rows.values(),sep='\n')
    print('03: k=3..80, all row permutations and pairwise disjoint cuts, passed')
