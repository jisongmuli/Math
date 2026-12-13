"""Standalone finite check for offset-tour construction, Python >= 3.10.
All data are generated here; no input files or deserialization. Not a proof."""
from random import Random
from collections import deque
from itertools import combinations,product
from math import ceil

def edge(g,u,v):g[u].append(v);g[v].append(u)
def add(g,u):
    v=len(g);g.append([]);edge(g,u,v);return v
def distances(g,root):
    d=[-1]*len(g)
    d[root]=0;queue=deque([root])
    while queue:
        u=queue.popleft()
        for v in g[u]:
            if d[v]==-1:
                d[v]=d[u]+1;queue.append(v)
    assert min(d)>=0
    return d
def rooted_cost(d,v,X):
    return tuple(max(min(d[v][x],d[v][y])+p*((d[x][y]-1)//2) for x,y in combinations(X,2)) for p in (0,2)) if len(X)>1 else (0,0)
def tour(g,c):
    ret=[]
    def walk(u,parent):
        ret.append(u)
        for v in g[u]:
            if v<c and v!=parent:
                walk(v,u)
                ret.append(u)
    walk(0,-1)
    assert len(ret)==2*c-1 and ret[-1]==0
    return ret[:-1] or [0]
def check(k,l,c,g,targets,rng,counts):
    R=k-1;s=R-l
    assert 1<=c<=l+1 and 1<=l<=R and len(targets)<=l
    assert set(range(c,len(g)))<=set().union(*(set(X) for _,X in targets))
    d=[distances(g,i) for i in range(len(g))]
    W=tour(g,c);L=len(W)
    marks=[]
    for v,X in targets+[(0,[])]*(l-len(targets)):
        a,b=rooted_cost(d,v,X)
        assert a+b<=2*(R+s)
        tau=rng.randint(b-R-2*s,R-a)
        if tau<0:counts['negative_offsets']+=1
        t=rng.choice([i for i,y in enumerate(W) if y==v])
        marks.append(((t+tau)%L,v,tau,X))
    marks.sort(key=lambda v:v[0])
    # Maximal prefix of cyclic gaps minus 2.
    a=max(range(l),key=lambda z:marks[z][0]-2*z)
    x=W[marks[a][0]]
    covered={u for u in range(len(g)) if d[x][u]<=R}
    assert all(i in covered for i in range(c))
    for j in range(l):
        y=(a+j)%l
        pos,v,tau,X=marks[y]
        delta=pos-marks[a][0]+(L if y<a else 0)
        assert 0<=delta<=2*j
        assert d[x][v]<=abs(delta-tau)<=max(tau,2*j-tau)
        miss=[u for u in X if d[x][u]>R]
        r=s+j
        assert all(d[u][w]<=2*r for u,w in combinations(miss,2))
        z=next(z for z in range(len(g)) if all(d[z][u]<=r for u in miss))
        covered.update(u for u in range(len(g)) if d[z][u]<=r)
    assert len(covered)==len(g)
    counts['instances']+=1;counts['vertices']+=len(g)

def small_geometry():
    count=0
    for b in range(1,9):
        for parents in product(*(range(i) for i in range(1,b+1))):
            g=[[]]
            for p in parents:add(g,p)
            d=[distances(g,i) for i in range(len(g))]
            A,B=rooted_cost(d,0,list(range(len(g))))
            assert A+B<=2*b-2
            count+=1
    print('all increasing parent arrays, b=1..8:',count)

def test():
    rng=Random(218306451)
    counts=dict(negative_offsets=0,instances=0,vertices=0)
    for k in range(2,18):
        for rep in range(160):
            l=k-1 if rep%2==0 else rng.randint(1,k-1)
            c=l+1 if rep%3 else rng.randint(1,l+1)
            g=[[]]
            for i in range(1,c):
                add(g,i-1 if rep%4==0 else rng.randrange(i))
            Xs=[]
            for i in range(l):
                root=rng.randrange(c)
                typ=(rep+i)%7
                size=k+(k-1-l) if typ!=3 else rng.randint(0,k)
                if typ==6:size+=rng.randint(1,5)
                nodes=[]
                for step in range(size):
                    p=root if not nodes or typ==6 else nodes[-1] if typ in [0,1] else rng.choice([root]+nodes)
                    nodes.append(add(g,p))
                if rep%12==0 and len(nodes)>1:nodes.append(root)
                Xs.append((root,nodes))
            check(k,l,c,g,Xs,rng,counts)
    print(counts)
if __name__=='__main__':
    assert __debug__
    small_geometry()
    test()

