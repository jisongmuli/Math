from functools import cache
import random,itertools
import networkx as nx

def find(t,k):
    n=len(t)
    distances=[dict(nx.single_source_shortest_path_length(t,u)) for u in range(n)]
    ecc=[max(r.values()) for r in distances]
    if max(ecc)>2*k or min(ecc)<k:return False
    roots=[u for u,e in enumerate(ecc) if e==k]
    full=(1<<n)-1
    ball=[[sum(1<<v for v,d in row.items() if d<=r) for r in range(k)] for row in distances]
    can1=False
    max_set=set()
    for c in roots:
        ds=distances[c]
        parents={c:c}
        order=[c]
        for u in order:
            for v in t[u]:
                if v!=parents[u]:
                    parents[v]=u
                    order.append(v)
        desc=[1<<u for u in t]
        for u in reversed(order[1:]):desc[parents[u]]|=desc[u]
        max_set.update([c,*list(t[c])])
        for pivot in [c,*list(t[c])]:
            left=full&~ball[pivot][k-1]
            allowed=[[ball[v][r]&desc[v] for v in t] for r in range(k-1)]
            @cache
            def solve(mask,r,down):
                if not mask:return True
                if r<0:return False
                mats=allowed[r] if down else [row[r] for row in ball]
                nexts=set(mask&~m for m in mats)
                return any(solve(part,r-1,down) for part in sorted(nexts,key=int.bit_count))
            if solve(left,k-2,True):return False
            can1|=solve(left,k-2,False)
    print('Failure of downward subtrees with pivot at center or neighbor; unrestricted possible:',can1, 'k',k,'edges',sorted(t.edges()),flush=True)
    return True

for k in range(3,10):
    n=k*k
    rng=random.Random(2042+k)
    if n<=16:
        candidates=nx.nonisomorphic_trees(n)
    else:
        candidates=(nx.from_prufer_sequence([rng.randrange(n) for _ in range(n-2)]) for j in range(15000))
    for t in candidates:
        if find(t,k):quit()
    print('Complete',k,flush=True)
