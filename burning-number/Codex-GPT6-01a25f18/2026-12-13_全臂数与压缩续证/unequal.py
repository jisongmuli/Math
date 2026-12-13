"""Build exact ball witnesses for new small unequal-arm cases."""
from collections import Counter
from itertools import combinations_with_replacement, product
from pathlib import Path
from functools import lru_cache
import json,gzip

def params(k,m):
    return [z for z in combinations_with_replacement(range(1,k+2*m),m)
            if sum(z)==m*k and all(k-2*(m-1-i)<=h<=k+2*i for i,h in enumerate(z))]

def search(k,N,arms,root):
    parent=[i+1 if i<root else max(root,i-1) for i in range(N)]
    depth=[abs(i-root) for i in range(N)]
    labels=[0]*N; height=[0]*N
    for i,(x,h) in enumerate(arms):
        j=len(parent)
        parent.extend([x]+list(range(j,j+h-1)))
        depth.extend(abs(x-root)+z+1 for z in range(h))
        labels.extend([1<<i]*h);height.extend(range(1,h+1))
    n=len(parent); assert n==k*k
    order=sorted(range(n),key=lambda i:-depth[i])
    mask=[1<<i for i in range(n)]; balls=[mask]
    for r in range(1,k):
        z=[x|mask[parent[i]] for i,x in enumerate(mask)]
        for i in range(n):z[parent[i]]|=mask[i]
        mask=z;balls.append(mask)
    @lru_cache(None)
    def visit(todo,free,taken):
        if not todo:return ()
        if not free:return None
        u=next(i for i in order if todo>>i&1)
        choices=[]
        for r in range(k):
            if free>>r&1:
                flag=labels[u] if height[u]>r else 0
                if not flag&taken:
                    rem=todo&~balls[r][u]
                    choices.append((rem.bit_count()+2*r,-r,u,flag,rem))
            u=parent[u]
        for _,a,u,flag,rem in sorted(choices):
            r=-a
            z=visit(rem,free^(1<<r),taken|flag)
            if z is not None:return ((r,u),)+z
        return None
    out=visit((1<<n)-1,(1<<k)-1,0)
    visit.cache_clear()
    return out

def generate(k,p):
    N=k*(k-p); n=0; rows=[]
    for pts in combinations_with_replacement(range(N),p):
        ms=Counter(pts)
        if len(ms)==p:continue
        for lengths in product(*(params(k,m) for m in ms.values())):
            arms=tuple((z,h) for z,L in zip(ms,lengths) for h in L)
            if all(h==k for z,h in arms):continue
            if arms>tuple(sorted((N-1-z,h) for z,h in arms)):continue
            n+=1
            for root in (0,N-1,N//2):
                proof=search(k,N,arms,root)
                if proof is not None:break
            if proof is None:
                print('NO WITNESS',k,p,arms,flush=True)
                continue
            rows.append((arms,proof))
    print('k, p, layouts, witnesses', k,p,n,len(rows),flush=True)
    return rows

if __name__=='__main__':
    result={f'{k},{p}':generate(k,p) for k,p in ((4,2),(6,3),(7,4),(8,3))}
    data=json.dumps(result,separators=(',',':')).encode()
    Path(__file__).with_name('unequal.json.gz').write_bytes(gzip.compress(data,mtime=0))
