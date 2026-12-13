"""Independent finite check, all new unequal-arm layouts. Standard library."""
import gzip, json, hashlib
from pathlib import Path
from itertools import product, combinations, groupby
if not __debug__:raise RuntimeError("Enable assertions")
def partitions(n):
    if n==0:
        yield ()
    for i in range(1,n+1):
        for tail in partitions(n-i):yield (i,)+tail

def cap_lists(k,m):
    # Enumerate compositions in the allowed intervals, without sorting first.
    bounds=[range(max(1,k-2*(m-i-1)),k+2*i+1) for i in range(m)]
    for vals in product(*bounds):
        if list(vals)==sorted(vals) and sum(vals)==k*m:yield vals

def check(k,p,rows):
    N=k*(k-p)
    W={tuple(map(tuple,arms)):sol for arms,sol in rows}
    assert len(W)==len(rows)
    layouts=0
    for counts in partitions(p):
        if len(counts)==p:continue
        for lens in product(*(cap_lists(k,c) for c in counts)):
            if all(h==k for line in lens for h in line):continue
            for xs in combinations(range(N),len(counts)):
                arms=tuple((x,h) for x,L in zip(xs,lens) for h in L)
                if arms>tuple((N-1-x,h) for x,L in reversed(list(zip(xs,lens))) for h in L):continue
                centers=W.pop(arms)
                positions=[(i,None,0) for i in range(N)]
                for j,(x,h) in enumerate(arms):positions.extend((x,j,d) for d in range(1,h+1))
                assert len(positions)==k*k
                reached=set();priv=set();spent=set()
                for r,v in centers:
                    assert 0<=r<k and r not in spent and 0<=v<len(positions)
                    spent.add(r)
                    x,i,s=positions[v]
                    if s>r:
                        assert i is not None and i not in priv
                        priv.add(i)
                    for idx,(y,j,t) in enumerate(positions):
                        dist=abs(s-t) if i==j and i is not None else s+abs(x-y)+t
                        if dist<=r:reached.add(idx)
                assert len(reached)==k*k
                layouts+=1
    assert not W
    print('checked',k,p,layouts)
    return layouts
if __name__=='__main__':
    raw=Path(__file__).with_name('unequal.json.gz').read_bytes()
    print('sha256',hashlib.sha256(raw).hexdigest())
    proofs=json.loads(gzip.decompress(raw))
    total=sum(check(k,p,proofs.pop(f'{k},{p}')) for k,p in [(4,2),(6,3),(7,4),(8,3)])
    assert not proofs
    print('total added unequal layouts',total)
