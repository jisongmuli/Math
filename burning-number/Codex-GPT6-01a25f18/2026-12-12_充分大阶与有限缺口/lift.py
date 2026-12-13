"""Find witnesses against lifting a minimal infeasible tree by a pendant path."""
from functools import lru_cache
import itertools
import networkx as nx


def plan(tree, k):
    masks = {}
    for v in tree:
        distances = nx.single_source_shortest_path_length(tree, v)
        for r in range(k):
            masks[v, r] = sum(1 << i for i, d in distances.items() if d <= r)
    @lru_cache(None)
    def dfs(mask, r):
        if not mask:
            return ()
        if r < 0:
            return None
        choices = {mask & ~masks[v, r]:v for v in tree}
        for rest in sorted(choices, key=int.bit_count):
            part = dfs(rest, r-1)
            if part is not None:
                return (choices[rest],) + part
        return None
    return dfs((1 << len(tree))-1, k-1)


def extend(tree, v, k):
    z=tree.copy()
    nx.add_path(z,[v]+list(range(len(tree),len(tree)+2*k+1)))
    seq=plan(z,k+1)
    if seq is not None:
        reached=set()
        for x in seq:
            reached=reached|{x}|{y for u in reached for y in z[u]}
        for _ in range(k+1-len(seq)):
            reached|={y for u in reached for y in z[u]}
        assert len(reached)==len(z)
    return seq


for k in range(2,5):
    n=k*k+1
    bad=0
    for tree in nx.nonisomorphic_trees(n):
        if plan(tree,k) is not None:
            continue
        bad+=1
        attempts={v:extend(tree,v,k) for v in tree}
        if all(seq is not None for seq in attempts.values()):
            print("k",k,"n",n,"bad trees examined",bad)
            print("edges",sorted(tree.edges()))
            print("valid center lists on all extensions",attempts)
            print("all leaf deletions feasible:",all(plan(nx.convert_node_labels_to_integers(tree.subgraph(set(tree)-{v})),k) is not None for v in tree if tree.degree(v)==1))
            break
    else:
        print("k",k,"n",n,"bad",bad,"each admits a bad extension")
