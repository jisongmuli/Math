"""Integer wing certificates for positive sets 1,2,3,R."""
from itertools import product, combinations, permutations
from functools import lru_cache

def splits(k,n):
    if k==1:
        yield (n,)
    else:
        for i in range(n+1):
            for t in splits(k-1,n-i):
                yield (i,)+t
@lru_cache(None)
def allowances(m):
    return sorted(set(tuple(sum(2*j+3 for j,x in enumerate(assignment) if x==i) for i in range(m)) for assignment in product(range(m),repeat=3)))
def check(xs,es,D,h=0):
    m=len(xs)
    for W in allowances(m):
        H=[min(x,max(0,x+2*e-w)) for x,e,w in zip(xs,es,W)]
        if m==3:
            if sum(H)-min(H)<D:return True
        else:
            if H[0]+H[1]<D and H[2]+H[3]<D and max(H[:2])+max(H[2:])+h<D:return True
    return False

def cases(D):
    n=D+14
    for x in range(1,D):
        for y in range(1,x+1):
            for z in range(D-y,y+1):
                if x+y+z>n:continue
                for E in splits(3,n-x-y-z):
                    if x+E[0]<D and y+E[1]<D:
                        yield (x,y,z),E,0
    for h in range(0,n-2*D+1):
        for t in range(D,n-D-h+1):
            for X in product(range(1,D),repeat=2):
                if X[0]<X[1] or not D<=sum(X)<=t:continue
                for Y in product(range(1,D),repeat=2):
                    if Y[0]<Y[1] or not D<=sum(Y)<=n-t-h:continue
                    for e in splits(2,t-sum(X)):
                        for f in splits(2,n-t-h-sum(Y)):
                            if all(x+u<D for x,u in zip(X+Y,e+f)) or (D==9 and h==0 and X==(5,5) and Y==(5,4) and e==(0,0) and f==(4,0)):
                                yield X+Y,e+f,h

if __name__=='__main__':
    for R in range(4,14):
        D=2*R+1
        bad=[];c=[0,0]
        for x,e,h in cases(D):
            c[len(x)-3]+=1
            if not check(x,e,D,h):bad.append((x,e,h))
        expect=[((5,4,5,4),(0,0,0,0),5)] if R==4 else []
        assert bad==expect
        print("R =",R,"three / four wings =",c,"remaining for the manual argument:",bad)
