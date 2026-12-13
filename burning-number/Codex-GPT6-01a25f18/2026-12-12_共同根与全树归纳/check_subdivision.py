"""Construct balls on every unlabeled skeleton up through 12 vertices.
Verify distances by BFS on the actual subdivision. Requires networkx."""
import networkx as nx
from collections import Counter

def verify(F):
    k=F.number_of_nodes()
    L=k+1
    s=k//2
    T=nx.Graph()
    T.add_nodes_from(F)
    paths={}
    for i,(u,v) in enumerate(F.edges):
        path=[u]+list(range(k+i*k,k+(i+1)*k))+[v]
        paths[u,v]=path
        paths[v,u]=path[::-1]
        nx.add_path(T,path)
    assert len(T)==k*k
    balls={}
    def add(r,center):
        assert r not in balls and 0<=r<k
        balls[r]=center
    def pay(path,labels):
        for r in labels:
            chunk=path[:2*r+1]
            if chunk:add(r,chunk[len(chunk)//2])
            path=path[2*r+1:]
        assert not path
    A,B=map(sorted,nx.bipartite.sets(F))
    if len(A)>len(B) or (len(A)==len(B) and max(F.degree(u) for u in A)<=2):
        A,B=B,A
    if max(dict(F.degree()).values())<=2:
        leaves=[v for v in T if T.degree(v)==1]
        pay(nx.shortest_path(T,*leaves),range(k))
        kind='path'
    elif k==4:
        u=A[0]
        x,y,z=F[u]
        add(3,paths[u,x][2])
        pay(paths[u,y][2:],[2])
        pay(paths[u,z][2:],[0,1])
        kind='k4'
    elif max(F.degree(u) for u in A)<=2:
        assert k%2==1 and len(A)==s
        G=nx.Graph()
        for v in A:
            x,y=F[v]
            G.add_edge(x,y,via=v)
        add(0,B[0])
        for i,(x,y) in enumerate(nx.bfs_edges(G,B[0]),1):
            v=G[x][y]['via']
            pay(paths[x,v][1:]+paths[v,y][1:],[i,k-i])
        kind='odd_two'
    else:
        star=max(A,key=F.degree)
        primary={u:next(iter(F[u])) for u in A}
        others=[(u,v) for u in A for v in F[u] if v!=primary[u]]
        fixed=[e for e in others if e[0]==star][:2]
        extra=[e for e in others if e not in fixed][:s-len(A)]
        groups={u:[v for v in F[u] if v!=primary[u] and (u,v) not in extra] for u in A}
        order=sorted(A,key=lambda u:(u!=star,not groups[u],F.degree(u)==1))
        if k%2==0 and len(A)==s:assert F.degree(order[-1])==1
        getj={}
        for j,(u,v) in zip(reversed(range(s)),[(u,primary[u]) for u in order]+extra,strict=True):
            r=k-s+j
            path=paths[u,v]
            if not j and k%2==0 and F.degree(u)==1:add(r,path[r])
            else:add(r,path[-1-r])
            if v==primary[u]:getj[u]=j
        t=0
        for u in order:
            for v in groups[u]:
                t+=1
                j=getj[u]
                assert j>=1 and (j==s-1 if t==1 else j>=s+1-t)
                start=2*(k-s+j)-L+1
                pay(paths[u,v][start:],[0,1] if t==1 else [t])
        assert t==k-s-1
        kind='star_even' if k%2==0 else 'star_odd'
    got=set()
    for radius,center in balls.items():
        got.update(nx.single_source_shortest_path_length(T,center,cutoff=radius))
    assert len(got)==k*k,(k,list(F.edges),balls,set(T)-got)
    return kind
if __name__=='__main__':
    count=Counter()
    for k in range(2,13):
        family=Counter(verify(F) for F in nx.nonisomorphic_trees(k))
        print(k,sum(family.values()),dict(family))
        count.update(family)
    print("PASS total",sum(count.values()),dict(count))
