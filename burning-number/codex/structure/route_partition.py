"""Recognition of the sufficient condition in note 41 for one input tree.

A certificate is a list of typed vertex sets and selected original edges.
None means that the condition did not apply. It is not a burning lower bound.
"""
from collections import deque
from typing import NamedTuple


class Block(NamedTuple):
    kind: str
    vertices: tuple


class Partition(NamedTuple):
    blocks: tuple
    selected: tuple


def _root(tree):
    n = len(tree)
    if not n:
        raise ValueError("expected a nonempty tree")
    edges = {(u, v) for u, row in enumerate(tree) for v in row}
    if (len(edges) != 2*n-2 or len(edges) != sum(map(len, tree))
            or any(u == v or (v, u) not in edges for u, v in edges)):
        raise ValueError("expected a simple undirected tree")
    parent = [-1]*n
    parent[0] = 0
    order = [0]
    for u in order:
        for v in tree[u]:
            if parent[v] == -1:
                parent[v] = u
                order.append(v)
    if len(order) != n:
        raise ValueError("disconnected tree")
    return parent, order


def validate(k, tree, partition):
    """Check the recovered blocks without using any DP costs or states."""
    _root(tree)
    owner = [-1]*len(tree)
    for i, (_, vertices) in enumerate(partition.blocks):
        assert vertices
        for v in vertices:
            assert 0 <= v < len(tree) and owner[v] == -1
            owner[v] = i
    assert -1 not in owner
    degree = [0]*len(partition.blocks)
    used = set()
    for u, v in partition.selected:
        assert v in tree[u] and owner[u] != owner[v]
        edge = (min(u, v), max(u, v))
        assert edge not in used
        used.add(edge)
        degree[owner[u]] += 1
        degree[owner[v]] += 1

    def farthest(v):
        dist = {v: 0}
        queue = deque([v])
        while queue:
            x = queue.popleft()
            for y in tree[x]:
                if owner[y] == owner[v] and y not in dist:
                    queue.append(y)
                    dist[y] = dist[x]+1
        assert len(dist) == len(partition.blocks[owner[v]].vertices)
        return x, dist[x]

    middle = main = positive = free = ends = 0
    for i, (kind, vertices) in enumerate(partition.blocks):
        size = len(vertices)
        path = all(sum(owner[w] == i for w in tree[v]) <= 2 for v in vertices)
        diameter = farthest(farthest(vertices[0])[0])[1]
        a = degree[i]
        if kind == "middle":
            assert a == 0 and diameter <= k-1
            middle += 1
            continue
        main += 1
        ends += int(a == 1)
        if kind == "free":
            assert a == 0 and ((path and size <= 2*k-2)
                               or diameter <= 2*(k-k//2))
            free += 1
        elif kind == "flat":
            assert path and size == 2*k and a in (0, 2)
        elif kind == "positive":
            assert path and size == 2*k+1 and a in (0, 1)
            positive += 1
        else:
            assert kind == "negative" and path and size == 2*k-1 and a in (0, 1)
    assert middle <= k % 2 and main <= k//2 and ends % 2 == 0
    assert main+positive-free-ends//2 <= k//2
    return main, positive, free, ends//2


def find_partition(k, tree):
    if k < 2:
        raise ValueError("note 41 assumes k >= 2")
    parent, order = _root(tree)
    K = k//2
    # State = closed main count, closed middle count, open mode,
    # open length or height, root degree on path, selected boundary edges.
    bounds = {"free": 2*(k-K)}
    if k % 2:
        bounds["middle"] = k-1
    tables = {}

    def finish(mode, length, marked):
        if mode != "path":
            if marked:
                return None
            return (0, 1, 0) if mode == "middle" else (1, 0, 0)
        if length < 2*k-1:
            return (1, 0, 0) if marked == 0 else None
        if length == 2*k:
            return (1, 0, 2) if marked in (0, 2) else None
        if marked not in (0, 1):
            return None
        return 1, 0, (4 if length == 2*k+1 else 2)-marked

    for v in reversed(order):
        table = {(0, 0, "path", 1, 0, 0): (0, (v, "path"))}
        for mode in bounds:
            table[0, 0, mode, 0, 0, 0] = (0, (v, mode))
        for w in tree[v]:
            if parent[w] != v:
                continue
            right = tables.pop(w)
            merged = {}

            def keep(state, score, how):
                m, z, mode, _, _, a = state
                if (m+(mode != "middle") > K or z+(mode == "middle") > k % 2
                        or a > 2 or (mode != "path" and a)):
                    return
                if state not in merged or score < merged[state][0]:
                    merged[state] = score, (left_trace, right_trace, w, how)

            for (m, z, mode, h, j, a), (s, left_trace) in table.items():
                for (n, y, typ, r, i, b), (t, right_trace) in right.items():
                    M, Z, score = m+n, z+y, s+t
                    if M > K or Z > k % 2:
                        continue
                    for selected in (0, 1):
                        delta = finish(typ, r, b+selected)
                        if delta is not None:
                            dm, dz, ds = delta
                            keep((M+dm, Z+dz, mode, h, j, a+selected),
                                 score+ds, selected)
                    if typ != mode:
                        continue
                    if mode == "path":
                        if j < 2 and i < 2 and h+r <= 2*k+1:
                            keep((M, Z, mode, h+r, j+1, a+b), score, -1)
                    elif h+1+r <= bounds[mode]:
                        keep((M, Z, mode, max(h, r+1), 0, 0), score, -1)
            table = merged
            if not table:
                return None
        tables[v] = table

    winner = None
    for (m, z, mode, h, _, a), (score, trace) in tables[0].items():
        delta = finish(mode, h, a)
        if delta is None:
            continue
        dm, dz, ds = delta
        if m+dm <= K and z+dz <= k % 2 and score+ds <= 2*K:
            key = (m+dm, score+ds, z+dz)
            if winner is None or key < winner[0]:
                winner = key, trace
    if winner is None:
        return None

    # Reconstruct from the chosen merge tree without recursing down long paths.
    stack = [winner[1]]
    selected, cuts, modes = [], set(), {}
    while stack:
        item = stack.pop()
        if len(item) == 2:
            modes[item[0]] = item[1]
            continue
        left, right, v, how = item
        stack.extend((left, right))
        if how >= 0:
            cuts.add(v)
            if how:
                selected.append((parent[v], v))
    groups, roots = {}, {}
    for v in order:
        r = v if v == 0 or v in cuts else roots[parent[v]]
        roots[v] = r
        groups.setdefault(r, []).append(v)
    blocks = []
    for root, vertices in groups.items():
        kind = modes[root]
        if kind == "path":
            kind = {2*k+1: "positive", 2*k: "flat", 2*k-1: "negative"}.get(
                len(vertices), "free")
        blocks.append(Block(kind, tuple(vertices)))
    result = Partition(tuple(blocks), tuple(selected))
    validate(k, tree, result)
    return result
