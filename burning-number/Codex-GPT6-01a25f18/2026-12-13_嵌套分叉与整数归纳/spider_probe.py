"""Reproduce exploratory balanced-arm checks, not used as a proof."""
from itertools import combinations
from functools import lru_cache
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'2026-12-12_全阶续推与反例约束'))
from gap_search import spider,balls,integer

@lru_cache(maxsize=512)
def masks(legs,r):
    return balls(spider(legs),r+1)

if __name__=='__main__':
    cnt=0
    for R in range(3,10):
        for m in range(3,min(R,6)+1):
            for U in combinations(range(1,R),m-1):
                S=U+(R,)
                n=sum(S)+R+m*(m+1)//2
                for c in (m,m+1,m+2):
                    l,e=divmod(n-1,c)
                    legs=(l,)*(c-e)+(l+1,)*e
                    B=masks(legs,R)
                    assert integer(n,[B[i] for i in S]),(S,legs)
                    cnt+=1
    print('Balanced arm probes at F(S), 3..9 max radius, 3..6 labels:',cnt)
