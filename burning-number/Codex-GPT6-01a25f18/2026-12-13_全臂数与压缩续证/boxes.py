"""Simultaneous obstruction test, by exact intersections of possible mark sets."""
from itertools import combinations
from functools import lru_cache
from period import choices,route
def tests(k,p,only=None):
    N=k*(k-p)
    out=[]
    for h,s,b,L,D in choices(k,p):
        if only!=None and b not in only:continue
        for lead in range(D,-1,-1):
            for rev in (False,True):
                f=[]
                for t in range(p-(b+1)//2):
                    m=sum(1<<i for i in range(N) if ((N-1-i if rev else i)+lead-b)%L>2*t+4*s)
                    f.append((p-t,m))
                out.append(tuple(f))
    return list(dict.fromkeys(out))

def solve(k,p,only=None,extra=(),limit=50000,trace=None):
    N=k*(k-p)
    strategies=tests(k,p,only)+list(extra)
    calls=0
    @lru_cache(None)
    def visit(X):
        nonlocal calls
        calls+=1
        if calls>limit:raise ValueError('limit')
        best=100000;node=None
        for st_id,st in enumerate(strategies):
            bound=0;opts=[]
            for c,m in st:
                possible=[];req=c
                for j,x in enumerate(X):
                    if x&m==x:req-=1
                    elif x&m:possible.append(j)
                if req<=0:
                    bound=100001;break
                if req>len(possible):continue
                cost=1
                for i in range(1,req+1):cost=cost*(len(possible)+1-i)//i
                if len(set(X))==1:cost=1
                bound+=cost
                if bound>=best:break
                opts.append((possible,req,m))
            if not bound:
                if trace is not None:trace[X]=st_id
                return None
            if bound<best:
                best=bound;node=opts;chosen=st_id
        if node is None:return tuple((x&-x).bit_length()-1 for x in X)
        if trace is not None:trace[X]=chosen
        children=set()
        for possible,req,m in node:
            for J in combinations(possible,req):
                z=list(X)
                for j in J:z[j]&=m
                child=tuple(sorted(z));children.add(child)
        for child in sorted(children,key=lambda x:-sum(i.bit_count() for i in x)):
            val=visit(child)
            if val is not None:return val
        return None
    try:
        bad=visit(((1<<N)-1,)*p)
        return calls,bad
    except ValueError:
        return calls,'limit'
if __name__=='__main__':
    for k in range(3,28):
        for p in range(1,k):
            if not route(k,p):
                print(k,p,solve(k,p,limit=1000),flush=True)
