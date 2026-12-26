"""Note 62. Greedy packing and transversal on one input tree."""
from collections import deque
from typing import NamedTuple

from forest_payment import Groups, ZERO, _merge, cover_groups
from route_partition import _root


class Packing(NamedTuple):
    # For even_packing, each entry of hits is an entire contracted vertex.
    blocks: tuple
    hits: tuple


def _recover(parent, order, hits):
    owners = {0: None}
    parts = {v: [] for v in hits}
    for v in order:
        owners[v] = v if v in parts else owners[parent[v]]
        if owners[v] is not None:
            parts[owners[v]].append(v)
    return tuple(tuple(parts[v]) for v in hits)


def packing(tree, base, d):
    """Maximum packing and minimum transversal for note 62, equation (3)."""
    parent, order = _root(tree)
    n = len(tree)
    size, state = [1]*n, [ZERO]*n
    hits = []
    for v in reversed(order):
        if size[v] >= 2*base-2+d and size[v]-1-state[v][-1] >= d+1:
            hits.append(v)
        elif v:
            u = parent[v]
            size[u] += size[v]
            state[u] = _merge(state[u], state[v])
    return Packing(_recover(parent, order, hits), tuple(hits))


def expand(tree, seeds):
    """Grow disjoint seeds simultaneously until all vertices have owners."""
    labels = [-1]*len(tree)
    queue = deque()
    for i, seed in enumerate(seeds):
        for v in seed:
            assert labels[v] == -1
            labels[v] = i
            queue.append(v)
    blocks = [[] for _ in seeds]
    while queue:
        v = queue.popleft()
        blocks[labels[v]].append(v)
        for u in tree[v]:
            if labels[u] < 0:
                labels[u] = labels[v]
                queue.append(u)
    assert -1 not in labels
    return tuple(map(tuple, blocks))


def cover_packing(k, tree, pairs=None, offset=0):
    """Return actual balls for the uniform threshold. None is inconclusive."""
    p = k//2 if pairs is None else pairs
    if p < 1 or offset < 0 or 2*(p+offset) > k:
        raise ValueError("invalid bands")
    base = k+offset
    d = -((2*p*base+1-len(tree))//p)
    result = packing(tree, base, d)
    if len(result.blocks) < p:
        return None
    groups = Groups(expand(tree, result.blocks[:p]))
    out = cover_groups(k, tree, groups, p, offset)
    assert out is not None
    return out


def even_packing(k, tree):
    """Note 62, section 4. Return packed sets and contracted hits in original IDs."""
    if k < 2 or k % 2 or len(tree) != k*k:
        raise ValueError("expected even k and a tree of order k squared")
    parent, order = _root(tree)
    size = [1]*len(tree)
    for v in reversed(order[1:]):
        size[parent[v]] += size[v]
    nodes, members, contracted = [0]*len(tree), [[0]], [[]]
    for v in order[1:]:
        u = nodes[parent[v]]
        if size[v] % 2:
            nodes[v] = u
            members[u].append(v)
        else:
            nodes[v] = len(contracted)
            members.append([v])
            contracted[u].append(nodes[v])
            contracted.append([u])
    assert all(len(row) % 2 == 0 for row in members)
    parent, order = _root(contracted)
    weight = [len(row)//2 for row in members]
    hits = []
    for v in reversed(order):
        if weight[v] >= k-1:
            hits.append(v)
        elif v:
            weight[parent[v]] += weight[v]
    parts = _recover(parent, order, hits)
    return Packing(tuple(tuple(t for w in block for t in members[w]) for block in parts),
                   tuple(tuple(members[v]) for v in hits))


def cover_even(k, tree):
    seeds = even_packing(k, tree).blocks
    if len(seeds) < k//2:
        return None
    # The recovery cut at each selected contracted node is an even-side edge.
    # Absorb the remaining connected root component into a neighboring seed.
    if len(seeds) > k//2:  # possible only at k=2
        assert k == 2
        return cover_groups(k, tree, Groups((tuple(range(len(tree))),)), 1)
    blocks = [list(seed) for seed in seeds]
    used = set().union(*seeds)
    left = set(range(len(tree)))-used
    if left:
        for block in blocks:
            if any(w in left for v in block for w in tree[v]):
                block.extend(left)
                break
    assert all(len(row) % 2 == 0 for row in blocks)
    out = cover_groups(k, tree, Groups(tuple(map(tuple, blocks))), k//2)
    assert out is not None
    return out
