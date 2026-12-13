"""Verify every endpoint choice in the connected constructions of note 05."""
from collections import deque
from itertools import product


def attach(n,a,l,x,y):
    # path vertices 0..n-1, second root n, then a arms of length l
    g=[[] for _ in range(n+1+a*l)]
    def edge(u,v):
        g[u].append(v)
        g[v].append(u)
    for i in range(1,n):edge(i-1,i)
    for i in range(a):
        for j in range(1,l+1):
            v=n+i*l+j
            edge(n if j==1 else v-1,v)
    edge(x,n+y)
    return g


def ball(g,c,r):
    q=deque([(c,0)])
    seen={c}
    while q:
        u,d=q.popleft()
        if d==r:continue
        for w in g[u]:
            if w not in seen:
                q.append((w,d+1))
                seen.add(w)
    return seen


def path_joins(n,m,radii):
    for x,y in product(range(n),range(m)):
        g=attach(n,1,m-1,x,y)
        allv=set(range(len(g)))
        if len(radii)==1:
            assert any(ball(g,i,radii[0])==allv for i in allv)
        else:
            a,b=radii
            assert any(allv-ball(g,i,a)<=ball(g,j,b) for i in allv for j in allv)
    return n*m


def arm_join(k,n,X,Y,Z):
    l=k-1
    for x,y in product(range(n),range(1+3*l)):
        arm=0 if y==0 else (y-1)//l
        pos=0 if y==0 else (y-1)%l+1
        shift={12:5,14:6 if pos==0 else 7,16:max(3,pos-4)}[k]
        g=attach(n,3,l,x,y)
        paid=ball(g,n+arm*l+shift,X)
        for j,r in zip([j for j in range(3) if j!=arm],(Y,Z)):
            paid.update(ball(g,n+j*l+l-r,r))
        assert len(paid)==len(g)
    return n*(1+3*l)


if __name__=='__main__':
    if not __debug__:raise RuntimeError("Run without -O")
    for k,n,c in ((12,4,(10,3,4)),(14,5,(11,4,5)),(16,8,(12,7,8))):
        print(k,'arm-path',arm_join(k,n,*c),'path-path',path_joins(n,n,(n,)))
    print(14,'short-long',path_joins(5,26,(12,3)))
    print('PASS')
