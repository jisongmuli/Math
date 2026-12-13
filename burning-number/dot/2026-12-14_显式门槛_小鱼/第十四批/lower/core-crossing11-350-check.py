"""Exact interval proof of core-crossing11-350.md, no sampling of metric trees."""
from fractions import Fraction as F
from functools import lru_cache
def n(x): return F(str(x))
e=n(.00035); th=n(.11); half=F(1,2); top=n(.27)
assert (1-2*th)*(2-top)*(2+top+n(.75)-4*e)>4
assert 2*n(.1896)>n(1.16)*(n(.16)+th)
for x in [n(.16),n(.73)]:assert x*(1-x)>th*(1+x)+4*e
assert (2-top)*(1-2*th)/2>n(.65)
assert (n(2.5)-4*e)*n(1.61)>4
@lru_cache(None)
def T(x,s):
    return max(F(0),2-x-4/(2+x+max(0,s)-4*e))
@lru_cache(None)
def phi(u):
    return max(F(0),min(n(1.5)-n(1.121)/u,half-n(.121)/u),2-2*e-2/u)
@lru_cache(None)
def Z(x,X,E):
    return X/8*sum(T(x,j*X/8-E) for j in range(1,8))
def done(L,H):
    if len(L)==2:
        x,B=H[0],L[1]
        return T(x,B)/2+Z(x,half,H[1]-half)>th*(2-L[0])
    x,B,b,w=L; X,P,c,W=H
    s=min(half,B); S=min(half,P); c=min(c,S)
    if b>c:return True
    ell=2-X; goal=th*(2-x)
    t=max(T(X,B),ell-2*W);r=ell-W
    assert r>0
    w=max(w,ell*(1-th/(1-S))/2)
    if w>W or w*(n(2.5)+x+max(0,B-c)-4*e)>4 or w+t>2-x or t*(1-S)>goal:return True
    p=max(F(0),phi(w)+x-min(2*c-B,c))
    if (1-S)*t+Z(X,s,P-b)+max(0,r-t)*min(p,1-S)>goal:return True
    return (w+t)*r*(phi(w+t)+phi(r)+x-P)>goal*(w+t+r)
def rec(L,H,depth=0):
    if done(L,H):return (1,depth)
    assert depth<50,(L,H)
    i=max(range(len(L)),key=lambda j:H[j]-L[j])
    a=L[:];b=H[:];a[i]=b[i]=(L[i]+H[i])/2
    n0,d0=rec(L,b,depth+1);n1,d1=rec(a,H,depth+1)
    return 1+n0+n1,max(d0,d1)
for lo,hi in [([0,.5],[.27,.75]),([0,0,0,.65],[.27,.75,.5,1.61])]:
    print("boxes/depth",rec(list(map(n,lo)),list(map(n,hi))))
print("PASS")
