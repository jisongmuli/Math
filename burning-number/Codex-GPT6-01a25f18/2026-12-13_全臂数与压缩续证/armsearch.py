"""Bare-path cases. Find one cover with at most one ball separated from the core per arm."""
from itertools import combinations_with_replacement
from functools import lru_cache
def build(k,p,positions,root=0):
    n=k*k; N=k*(k-p)
    parent=[i+1 if i<root else max(root,i-1) for i in range(N)]
    depth=[abs(i-root) for i in range(N)]
    for x in positions:
        first=len(parent)
        parent.extend([x]+list(range(first,first+k-1)))
        depth.extend(abs(x-root)+j+1 for j in range(k))
    order=sorted(range(n),key=lambda i:-depth[i])
    mask=[1<<i for i in range(n)]
    balls=[mask]
    for r in range(1,k):
        z=[x|mask[parent[i]] for i,x in enumerate(mask)]
        for i in range(n):z[parent[i]]|=mask[i]
        mask=z;balls.append(mask)
    return N,parent,order,balls
def solve(k,p,pos,root=0):
    N,par,order,balls=build(k,p,pos,root)
    @lru_cache(None)
    def rec(todo,free,taken):
        if not todo:return ()
        if not free:return None
        u=next(i for i in order if todo>>i&1)
        options=[]
        for r in range(k):
            if free>>r&1:
                flag=0 if u<N or (u-N)%k<r else 1<<((u-N)//k)
                if not flag&taken:
                    rem=todo&~balls[r][u]
                    options.append((rem.bit_count()+2*r,-r,u,flag,rem))
            u=par[u]
        for _,a,u,flag,rem in sorted(options):
            r=-a
            z=rec(rem,free^(1<<r),taken|flag)
            if z is not None:return ((r,u),)+z
        return None
    out=rec((1<<(k*k))-1,(1<<k)-1,0)
    rec.cache_clear()
    return out

def test(k,p):
    N=k*(k-p);bads=[];total=0
    for pos in combinations_with_replacement(range(N),p):
        if pos>tuple(N-1-x for x in pos[::-1]):continue
        total+=1
        for root in (0,N-1,N//2):
            proof=solve(k,p,pos,root)
            if proof is not None:break
        if proof is None:bads.append(pos)
    print(k,p,total,len(bads),bads[:5],flush=True)
if __name__=='__main__':
    for k,p in [(4,2),(6,3),(7,4),(8,3)]:test(k,p)
