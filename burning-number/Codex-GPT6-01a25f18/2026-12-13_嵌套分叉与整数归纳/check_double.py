"""Check true branches against two-ray replacement and note 10's lifting rule."""
import networkx as nx
from check_extensions import full,extend
from itertools import combinations

def geometry(A):
    h=max(nx.single_source_shortest_path_length(A,0).values())
    return h,nx.diameter(A)

def rays(t,u,h,d):
    return extend(extend(t,{u:h}),{u:d-h})

def graft(t,u,A):
    g=t.copy()
    labels={0:u}
    for i,x in enumerate((q for q in A if q!=0),start=1):
        labels[x]=max(t)+i
    g.add_edges_from((labels[v],labels[w]) for v,w in A.edges())
    return g

def branches():
    for n in range(4,9):
        for a in nx.nonisomorphic_trees(n):
            if nx.diameter(a)==n-1:continue
            for v in a:
                yield nx.relabel_nodes(a,{0:v,v:0},copy=True)

def main():
    As=list(branches())
    counts=[0,0,0,0,0]
    lifts=0
    for p in [2,3,4]:
        S=tuple(range(1,p))
        U=nx.path_graph(p*p)
        assert not full(U,S)
        for j,A in enumerate(As):
            u=(j*37+1)%(p*p)
            h,d=geometry(A)
            T=graft(U,u,A)
            B=rays(U,u,h,d)
            if j%3==1:
                A2=As[(j+97)%len(As)]
                v=(u+1)%(p*p)
                T=graft(T,v,A2)
                B=rays(B,v,*geometry(A2))
                counts[4]+=1
            yes=full(T,(0,)+S)
            assert full(B,(0,)+S)==yes
            counts[0]+=1
            counts[1]+=yes
            if j%3!=1:
                straight=extend(U,{u:d})
                weak=full(straight,(0,)+S)
                assert not weak or yes
                counts[2]+=yes and not weak
                counts[3]+=weak
            if j%10==0:
                s=h
                assert full(T,tuple(range(s,p+s))) if j%3!=1 else True
                if j%3!=1:lifts+=1
    print('10: inputs, feasible, lost by single-diameter path, single-diameter path feasible, two-attachment inputs:',*counts)
    print('10: elementary lifted instances paid using high labels only:',lifts)
    print('rooted non-path test inputs:',len(As))
if __name__=='__main__':main()
