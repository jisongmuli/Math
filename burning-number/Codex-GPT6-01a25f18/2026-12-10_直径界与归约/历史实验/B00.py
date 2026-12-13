from functools import cache
from random import Random
import itertools
import networkx as nx

def admissible(rs):
    return all(2*sum(rs[:i])<=i*rs[i] for i in range(1,len(rs)))
sets=[rs for k in range(2,6) for rs in itertools.combinations_with_replacement(range(8),k)
      if admissible(rs) and rs[-1]>0]

def oracle(T):
    n=len(T)
    root=0
    par=[0]*n
    order=[0]
    for v in order:
        for w in T[v]:
            if v==0 or w!=par[v]:
                par[w]=v
                order.append(w)
    bit=[0]*n
    for i,v in enumerate(order):bit[v]=1<<i
    masks=[[bit[v]] for v in range(n)]
    for r in range(1,8):
        for v in range(n):
            b=masks[v][-1]
            for w in T[v]:b|=masks[w][r-1]
            masks[v].append(b)
    rows=[]
    for v in order:
        c=v
        row=[]
        for r in range(8):
            row.append(masks[c][r])
            c=par[c]
        rows.append(row)
    @cache
    def can(todo,rs):
        if not todo: return True
        if not rs: return False
        row=rows[todo.bit_length()-1]
        for i,r in enumerate(rs):
            if i and r==rs[i-1]: continue
            if can(todo&~row[r],rs[:i]+rs[i+1:]): return True
        return False
    return lambda rs:can((1<<n)-1,rs)

for n in range(4,34):
    elig=[rs for rs in sets if sum(2*r+1 for r in rs)>=n and rs[-1]<(n-1+1)//2]
    # Test the hardest budgets first. Discard any budget larger at every coordinate
    # than a budget with the same number of radii that is already retained.
    reduced=[]
    for rs in sorted(elig,key=lambda s:(len(s),sum(s),s)):
        if not any(len(bs)<=len(rs) and all(a>=b for a,b in zip(rs[::-1],bs[::-1])) for bs in reduced):
            reduced.append(rs)
    if not reduced:continue
    rng=Random(n+19)
    candidates=nx.nonisomorphic_trees(n) if n<=14 else (nx.from_prufer_sequence([rng.randrange(n) for _ in range(n-2)]) for _ in range(1800))
    for t in candidates:
        can=oracle(t)
        for rs in reduced:
            if not can(rs):
                print('Counterexample to prefix-average condition:',n,rs,sorted(t.edges()),flush=True)
                quit()
    print('Complete',n,'minimal candidate radius sets',len(reduced),flush=True)
