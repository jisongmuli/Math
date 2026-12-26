"""Construct a cover under note 44, inequality (3), for one fixed partition.

burn_virtual(adj, core, pieces) takes a tree on vertices 0,...,n-1,
a nonempty collection of core vertices, and k >= 3 pairs
(root_in_core, vertices_outside_core). Outside lists partition the
noncore vertices. Each list together with its root induces a tree.
Returns a radius-to-center dictionary, or None if the prescribed partition
does not meet this test. The function does not search over trees or orders.
"""
from itertools import permutations


def _walk(adj, source, region=None):
    dist, parent = {source: 0}, {source: None}
    order = [source]
    for u in order:
        for v in adj[u]:
            if v not in dist and (region is None or v in region):
                dist[v], parent[v] = dist[u]+1, u
                order.append(v)
    return dist, parent, order


def _plan(arms, order, parent, budget):
    # State z -> (cost, backpointer). None as a state denotes +infinity.
    local = {v: [] for v in order}
    for i, (w, _, _, costs) in enumerate(arms):
        local[w].append({-c: (price, (i, c)) for c, price in enumerate(costs)})

    def combine(left, right):
        if not left or not right:
            return {}
        result = {}
        for z, (cost, rec) in left.items():
            for y, (extra, sub) in right.items():
                if z is not None and y is not None and z+y < 0:
                    continue
                v = y if z is None else z if y is None else min(z, y)
                total = cost + extra
                if total <= budget and (v not in result or total < result[v][0]):
                    result[v] = total, (rec, sub)
        return result

    for v in reversed(order):
        table = {None: (0, None)}
        for other in local.pop(v):
            table = combine(table, other)
        if not table:
            return None
        if parent[v] is not None:
            local[parent[v]].append({None if z is None else z+1: val
                                     for z, val in table.items()})
    stack = [min(table.values(), key=lambda val: val[0])[1]]
    shifts = [None]*len(arms)
    while stack:
        rec = stack.pop()
        if rec is None:
            continue
        if isinstance(rec[0], int):
            shifts[rec[0]] = rec[1]
        else:
            stack.extend(rec)
    return shifts


def burn_virtual(adj, core, pieces):
    n, k = len(adj), len(pieces)
    core = set(core)
    nodes = set(range(n))
    if not core or not core <= nodes or k < 3:
        raise ValueError("Require a nonempty core and at least three pieces")
    edges = {(a, b) for a in range(n) for b in adj[a]}
    if (len(edges) != 2*(n-1) or sum(map(len, adj)) != len(edges)
            or any(a == b or (b, a) not in edges for a, b in edges)
            or len(_walk(adj, 0)[0]) != n):
        raise ValueError("Expected a tree with symmetric adjacency lists")
    base = min(core)
    depth, parent, order = _walk(adj, base, core)
    if len(order) != len(core):
        raise ValueError("Disconnected core")
    seen, arms = set(core), []
    m = k-1
    for w, outside in pieces:
        block = set(outside)
        if w not in core or not block <= nodes or seen & block:
            raise ValueError("Invalid root or overlapping pieces")
        seen.update(block)
        block.add(w)
        dist = _walk(adj, w, block)[0]
        if len(dist) != len(block):
            raise ValueError("Disconnected piece")
        tip = max(dist, key=dist.get)
        far = _walk(adj, tip, block)[0]
        if max(far.values()) > m:
            return None
        # b(c) and (b(c)-c)_+ for each admissible choice.
        fees = [max(0, max((far[v]+1)//2 - (m-c-dist[v]+1)//2 for v in block))
                for c in range(m-dist[tip]+1)]
        arms.append((w, dist, fees, [max(0, b-c) for c, b in enumerate(fees)]))
    if seen != nodes:
        raise ValueError("Missing vertices")
    if len(core) > k:
        return None
    c = _plan(arms, order, parent, k-len(core))
    if c is None:
        return None
    b = [arm[2][c[i]] for i, arm in enumerate(arms)]
    roots = [arm[0] for arm in arms]
    root_dist = {w: _walk(adj, w, core)[0] for w in set(roots)}
    indices = range(k)
    gap = [[root_dist[roots[i]][roots[j]]-c[i]-c[j] for j in indices]
           for i in indices]
    remaining, balls = set(indices), {}

    def place(radius, targets):
        assert radius not in balls
        if not targets:
            return  # This nominal tail is empty.
        x = next(iter(targets))
        d = _walk(adj, x)[0]
        x = max(targets, key=d.get)
        d, prev, _ = _walk(adj, x)
        y = max(targets, key=d.get)
        assert d[y] <= 2*radius
        for _ in range(d[y]//2):
            y = prev[y]
        balls[radius] = y

    def group(large, main, satellites):
        targets = set(arms[main][1])
        if large == m:
            targets.update(core)  # The projected first center covers the core.
        remaining.remove(main)
        for j, small in satellites:
            prefix = m-c[j]-(2*small+1-2*b[j])
            levels = arms[j][1]
            tail = {v for v, p in levels.items() if p > prefix}
            targets.update(set(levels)-tail)
            place(small, tail)
            remaining.remove(j)
        place(large, targets)

    # The three-end lemma guarantees one oriented initial triple.
    a, u, v = next((a, u, v) for a, u, v in permutations(indices, 3)
                   if gap[a][u]+2*b[u] <= 1 and gap[a][v]+2*b[v] <= 3
                   and gap[u][v]+2*(b[u]+b[v]) <= 4)
    group(m, a, [(u, 0), (v, 1)])
    h, low = 1, 2
    while low < k//2:
        q, s = k//2-low, low-h
        active = set(remaining)
        pairs, triple = [], None
        while active and len(pairs) < q:
            i = max(active, key=lambda j: depth[roots[j]]-c[j]+b[j])
            active.remove(i)
            neighbors = [j for j in active if gap[i][j]+b[i]+b[j] <= 2*s+1]
            if not neighbors:
                continue
            if len(neighbors) > 1 and q >= 2:
                triple = sorted([i, *neighbors[:2]], key=lambda j: -b[j])
                break
            j = neighbors[0]
            active.remove(j)
            pairs.append((i, j) if b[i] >= b[j] else (j, i))
        if triple:
            a, u, v = triple
            group(m-h, a, [(u, low), (v, low+1)])
            h, low = h+1, low+2
        else:
            assert len(pairs) == q
            for a, u in pairs:
                group(m-h, a, [(u, low)])
                h, low = h+1, low+1
    for i in sorted(remaining):
        group(m-h, i, [])
        h += 1
    assert h+low == k
    return balls
