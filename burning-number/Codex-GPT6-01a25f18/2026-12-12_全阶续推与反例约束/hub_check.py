"""Construct integer covers on square-order examples from notes 08 and 09."""
from construct_07 import verify
from collections import deque
from random import Random
rng=Random(31891)

def example(k,p,g,mode):
    n=k*k; N=n-p*(k+1)
    assert N>=g and p>=g+1
    tree=[[] for _ in range(n)]
    def link(a,b):
        tree[a].append(b);tree[b].append(a)
    for i in range(1,N):link(i-1,i)
    groups=[[] for _ in range(g)]
    # The first hub always receives two or more components.
    for i in range(p):
        j=0 if i<2 else 1+(i-2)%(g-1) if g>1 else 0
        start=N+i*(k+1)
        link(j,start)
        for v in range(start+1,start+k+1):
            pred=v-1
            if mode=='fork' and v==start+k:pred-=1
            if mode=='random' and rng.random()<0.30:pred=rng.randrange(start,v)
            link(pred,v)
        groups[j].append(list(range(start,start+k+1)))

    def dist(src):
        q=[src];d={src:0}
        for x in q:
            for y in tree[x]:
                if y not in d:d[y]=d[x]+1;q.append(y)
        return d
    def fit(points,r):
        if not points:return None
        if len(points)==1:return points[0]
        a=max(points,key=dist(points[0]).get)
        par={a:None};depth={a:0};q=[a]
        for x in q:
            for y in tree[x]:
                if y not in par:
                    depth[y]=depth[x]+1;par[y]=x;q.append(y)
        b=max(points,key=depth.get)
        assert depth[b]<=2*r
        for _ in range(depth[b]//2):b=par[b]
        return b
    plan={};nextlow=0
    for j,F in enumerate(groups):
        R=k-1-j;ctr=j
        def remaining(c):
            d=dist(c)
            return sorted([[v for v in U if d[v]>R] for U in F],key=len)
        X=remaining(ctr)
        if j==0 and min(map(len,X))>=2:
            ctr=F[0][0]
            X=remaining(ctr)
        plan[R]=ctr
        for pts in X:
            c=fit(pts,nextlow)
            if c is not None:plan[nextlow]=c
            nextlow+=1
    pos=0
    for r in range(p,k-g):
        plan[r]=min(N-1,pos+r)
        pos+=2*r+1
    assert pos>=N or N==1
    verify(tree,plan,k)

if __name__=='__main__':
    cases=0
    for pattern in ['path','fork','random']:
        for k in range(4,27):
            example(k,k-1,1,pattern);cases+=1
        for k in range(8,49,2):
            for g in range(1,k//8+1):
                example(k,k//2,g,pattern);cases+=1
    print('08/09: square-order examples with path, fork or irregular branches, direct propagation passed:',cases)
