"""Exact base cases for the sharp jump obstruction theorem. No external dependency."""
from itertools import permutations, combinations, accumulate
from math import factorial, comb
def check(k):
    S=k*k
    hit=[0]*S
    for j,P in enumerate(permutations(range(1,2*k,2))):
        for cut in list(accumulate(P))[:-1]:
            hit[cut]|=1<<j
    pairs=[hit[i]|hit[i+1] for i in range(S-1)]
    all_orders=(1<<factorial(k))-1
    bad=[]
    q=k-1
    count=0
    for c in combinations(range(1,S-q),q):
        starts=[a+i for i,a in enumerate(c)]
        assert starts[-1]<=S-2
        block=0
        for a in starts:
            block|=pairs[a]
        count+=1
        if block==all_orders:
            bad.append(tuple(x for a in starts for x in (a,a+1)))
    assert count==comb(S-q-1,q)
    expect={tuple(range(3,2*k+1)),tuple(range(S-2*k,S-2))} if k>=3 else set()
    assert set(bad)==expect
    print('k =',k,'disjoint families =',count,'all forbidden sets blocking every order =',bad)
if __name__=='__main__':
    for k in range(2,7):check(k)
