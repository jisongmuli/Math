"""Independent verifier of the finite part. Only Python stdlib. Run without -O."""
from itertools import combinations,combinations_with_replacement
from functools import lru_cache
from pathlib import Path
from collections import Counter
import gzip,json,hashlib
if not __debug__:raise SystemExit('Assertions are required. Run without -O.')

def check_phase(k,p,rows):
    N=k*(k-p)
    rule={tuple(X):tuple(tr) for X,tr in rows}
    assert len(rule)==len(rows)
    @lru_cache(None)
    def fail_intervals(s,x,rev):
        # Rebuild from actual coordinates, without importing the proof search.
        h=k-p-s; L=2*p+4*s; b=L-k-2*s
        assert 0<=s<k-p and 0<=b and 0<=x<=L*h-N and rev in (0,1)
        out=[]
        for t in range(p):
            if 2*(s+t)+1>=k:continue
            mask=0
            for z in range(N):
                pos=(N-1-z if rev else z)+x
                row,col=divmod(pos,L)
                assert 0<=row<h
                delta=(col-b)%L
                if delta>2*(s+t)+2*s:mask|=1<<z
            out.append((p-t,mask))
        return out
    seen=set()
    def check(X):
        if X in seen:return
        assert X in rule
        for need,mask in fail_intervals(*rule[X]):
            maybe=[]
            for i,V in enumerate(X):
                intersection=V&mask
                if intersection==V:need-=1
                elif intersection:maybe.append(i)
            assert need>0
            for ids in combinations(maybe,need):
                Y=list(X)
                for i in ids:Y[i]&=mask
                Y=tuple(sorted(Y))
                assert all(Y) and sum(Y)<sum(X)
                check(Y)
        seen.add(X)
    check(((1<<N)-1,)*p)
    assert seen==set(rule)
    return len(seen)

def check_cover(k,p,rows):
    N=k*(k-p)
    proofs={tuple(X):W for X,W in rows}
    assert len(proofs)==len(rows)
    count=0
    for X in combinations_with_replacement(range(N),p):
        if X>tuple(N-1-z for z in reversed(X)):continue
        centers=proofs[X]
        # Explicit graph, independent distance propagation and ball/arm incidences.
        adj=[[] for _ in range(k*k)]
        def edge(u,v):adj[u].append(v);adj[v].append(u)
        for i in range(1,N):edge(i-1,i)
        for i,z in enumerate(X):
            q=N+i*k
            edge(z,q)
            for j in range(1,k):edge(q+j-1,q+j)
        used=set(); paid=set(); private=set()
        for r,v in centers:
            assert 0<=r<k and r not in used and 0<=v<k*k
            used.add(r)
            front={v}
            for t in range(r):front|={w for z in front for w in adj[z]}
            paid|=front
            if min(front)>=N:
                arms={(z-N)//k for z in front}
                assert len(arms)==1 and private.isdisjoint(arms)
                private|=arms
        assert len(paid)==k*k
        count+=1
    assert count==len(rows)
    return count

def run():
    raw=Path(__file__).with_name('proofs.json.gz').read_bytes()
    print('sha256',hashlib.sha256(raw).hexdigest())
    cases=json.loads(gzip.decompress(raw))
    cs=Counter();ns=Counter()
    for p in range(1,8):
        for k in range(p+1,38):
            d=k-p
            if d==1 or d==2 and p>=4 or d>=3 and (d-2)*p>=d*(d-1):
                continue
            if p<=(k+1)//2:
                eps=[k-1-2*((k-1)//2-i) for i in range(p)]
                q=sum((x+1)//2 for x in eps)
                if q<=d-2 or (q==d-1 and sum(eps)<2*q):continue
            ty,rows=cases.pop(f'{k},{p}')
            assert ty in {'phase','cover'}
            size=(check_phase if ty=='phase' else check_cover)(k,p,rows)
            if ty=='cover':print('direct',k,p,'checked',size)
            cs[ty]+=1;ns[ty]+=size
    assert not cases
    print('verified parameter pairs',dict(cs),'phase boxes / actual covers',dict(ns))
if __name__=='__main__':run()
