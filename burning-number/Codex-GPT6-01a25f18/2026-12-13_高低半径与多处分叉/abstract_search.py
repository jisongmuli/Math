"""Explore the unadjusted payment bound of fresh_5_atom, §4."""
from itertools import combinations_with_replacement as cwr
from functools import lru_cache
from sys import argv


def feasible(K, rows):
    @lru_cache(None)
    def rec(slots, low):
        if not slots:
            return ()
        p = len(slots)-1
        for row in set(slots):
            cost = tuple(v-p for v in row if v>p)
            rest = list(low)
            for a in cost:
                if not rest or rest[-1] < a:
                    break
                rest.remove(next(x for x in rest if x>=a))
            else:
                rem=list(slots)
                rem.remove(row)
                r=rec(tuple(rem),tuple(rest))
                if r is not None:return (row,)+r
        return None
    return rec(tuple(rows),tuple(range(1,K)))


def exhaustive(K):
    cap=2*K*K
    types=[(0,())]
    for n in range(1,K+1):
        for row in cwr(range(1,K),n):
            fee=min(2*row[0]+sum(K+v for v in row[1:]),sum(K+v for v in row))
            if fee<=cap:types.append((fee,row))
    types.sort()
    cnt=0
    def build(remaining,rows,i):
        nonlocal cnt
        if len(rows)==K:
            if remaining>=2:return
            cnt+=1
            if feasible(K,rows) is None:
                print("fail",K,cap-remaining,rows,flush=True)
                raise SystemExit
            return
        for j in range(i,len(types)):
            w,row=types[j]
            if w*(K-len(rows))>remaining:break
            build(remaining-w,rows+(row,),j)
    build(cap,(),0)
    print('tested budget boundary',K,cnt,flush=True)

if __name__=='__main__':
    for v in argv[1:]:exhaustive(int(v))
