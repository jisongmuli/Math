"""Branch-count check. Histograms enumerate signatures, not sample trees.
Python 3. No third-party dependencies."""
from functools import lru_cache
from itertools import combinations_with_replacement, product
from collections import Counter
import sys
def block(q,n):
    # r=p can always cover. e=n-q extra nodes outside a fixed longest path.
    return min(q-1,n//2,2+n-q)
def badtypes(q,lo):
    p=q-1
    for d in range(lo,5):
        for a in range(d-1,4):
            for e in range(a+2-d):
                f=a+1-d-e
                # long child has p+e vertices. All remaining children use p-a+f vertices.
                # second subtree may require the extra common root.
                n=2*q-d
                r=min(block(q,n),p-a//2)
                l=min(p-1,(p+e)//2,2+e)
                s=min(p-a,(p-a+f+1)//2,(4-a)//2+f)
                yield (d,r,l,s)
def table(q,n):
    # Whole, plus sufficient two-ball and three-ball options for any connected n-point tree
    yield (block(q,n),)
    for r in range(1,q):
        if n>3*r+2:continue
        a=max(0,(n-1)//2-r)
        if a<r:yield (r,a)
        for b in range(1,r):
            a=max(0,(n-2)//2-b-r,(n+2)//3-1-r)
            if a<b and n<=4*r+3:yield (r,b,a)
def jobs(q,T,extra=False):
    d,r,l,s=T
    L=[(r,),(l,s)]
    if s==2:L.append((l,1,0))
    if extra:
        L+=list(table(q,2*q-d))
    return L
def fits(q,j):
    return len(j)<=q and all(r<=q-1-i for i,r in enumerate(sorted(j,reverse=True)))
def plan(q,options):
    @lru_cache(None)
    def dfs(i,j):
        if i==len(options):return ()
        slots=q-len(j)-(len(options)-i-1)
        for w in options[i]:
            if len(w)>slots:continue
            v=tuple(sorted(j+w,reverse=True))
            if fits(q,v):
                tail=dfs(i+1,v)
                if tail is not None:return (w,)+tail
    return dfs(0,())
def lists(lo,hi,num,total):
    if num==0:
        if total==0:yield ()
        return
    for i in range(max(lo,total-(num-1)*hi),min(hi,total//num)+1):
        for a in lists(i,hi,num-1,total-i):yield (i,)+a
def cases(q,xmin=2):
    for x in range(xmin,6):
        for g in range(6-x):
            lam=x+g-1
            types=sorted(set(badtypes(q,lam)))
            for u in range(1,(q*q-x-g*q)//(2*q-4)+1):
                if u*(2*q-lam)+g*(2*q+1-lam)<q*q-x:continue
                for bp in combinations_with_replacement(types,u):
                    N=q*q-x-sum(2*q-b[0] for b in bp)
                    for gp in lists(q,2*q+1-lam,g,N):
                        yield x,g,bp,gp
def check(q,xmin=2):
    stat=Counter()
    errors=[]
    for x,g,bp,gp in cases(q,xmin):
        options=[[(block(q,n),)] for n in gp]+[jobs(q,t) for t in bp]
        if plan(q,options) is not None:
            stat['simple']+=1
            continue
        opt=[list(table(q,n)) for n in gp]+[jobs(q,t,True) for t in bp]
        if plan(q,opt) is not None:
            stat['aux']+=1
            continue
        stat['failed']+=1
        if len(errors)<7:errors.append((x,g,bp,gp))
    print('q',q,dict(stat),flush=True)
    for err in errors:print('    ',err,flush=True)
if __name__=='__main__':
    for q in range(int(sys.argv[1]),int(sys.argv[2])+1):check(q,3)
