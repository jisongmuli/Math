"""Explore tight obstacles for odd jumps. Coordinates start at 1."""
from functools import lru_cache
from itertools import combinations,product
def solve(n,show=True):
    end=n*n
    length=tuple(range(1,2*n,2))
    sums=[sum(t for j,t in enumerate(length) if (1<<j)&i) for i in range(1<<n)]
    @lru_cache(None)
    def witness(hit):
        live=[None]*(1<<n)
        live[0]=()
        for i,v in enumerate(sums):
            if live[i] is None:continue
            for bit,t in enumerate(length):
                if (1<<bit)&i:continue
                if hit>>(v+t)&1:continue
                nxt=i|(1<<bit)
                if live[nxt] is None:
                    live[nxt]=live[i]+(v+t,)
                    if nxt==len(live)-1:return live[nxt][:-1]
        return None
    bad=set()
    seen=set()
    def rec(hit,left):
        if hit in seen:return
        seen.add(hit)
        p=witness(hit)
        if p is None:
            assert left==0
            bad.add(hit)
        elif left:
            for v in p:
                for x in [v-1,v]:
                    if 1<=x<end-1 and not hit&(3<<x):
                        rec(hit|(3<<x),left-1)
    rec(0,n-1)
    if show:
        print(n,'bad',len(bad),'visited',len(seen))
        for m in sorted(bad)[:25]:
            print([i for i in range(end) if m>>i&1])
    return bad
if __name__=='__main__':
    for i in range(2,8):solve(i)
