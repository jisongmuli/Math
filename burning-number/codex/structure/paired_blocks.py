"""Construct covers for notes 33 and 34. No search over trees or orders.

burn_tree(k, adj) takes a positive k and one k^2-vertex tree given by
symmetric adjacency lists on vertices 0,...,k^2-1. A None result excludes
the prescribed sizes only (including one k-vertex block for odd k).
A solution maps used radii to centers.
"""
from collections import deque


def _root(adj):
    n = len(adj)
    if not n or sum(map(len, adj)) != 2 * (n - 1):
        raise ValueError("Expected a tree")
    parent = [-1] * n
    parent[0] = 0
    order = [0]
    for x in order:
        for y in adj[x]:
            if parent[y] == -1:
                parent[y] = x
                order.append(y)
    if len(order) != n:
        raise ValueError("Disconnected input")
    return order, parent


def _positions(bits):
    while bits:
        bit = bits & -bits
        yield bit.bit_length() - 1
        bits -= bit


def partition(k, adj):
    """Note 34 (6)-(7). Keeping a compulsory edge is equivalent to contraction."""
    if k < 1 or len(adj) != k*k:
        raise ValueError("Need positive k and k^2 vertices")
    order, parent = _root(adj)
    if k <= 2:
        return [order]
    valid = sum(1 << i for i in (2*k - 2, 2*k, 2*k + 2))
    # Bit index r + stride*z: open size r and z completed middle blocks.
    # The stride leaves room for adding two sizes before truncation.
    stride = 4*k + 5
    mask = (1 << (2*k + 3)) - 1
    finish = [valid]
    if k % 2:
        mask |= mask << stride
        finish.append((valid << stride) | (1 << k))
    open_sizes = [2] * len(adj)
    branch_size = [1] * len(adj)
    before = {}
    options = {}
    for child in reversed(order[1:]):
        p = parent[child]
        size = branch_size[child]
        branch_size[p] += size
        odd = size % 2
        even_part = size - odd*k
        j = (even_part + k) // (2*k)
        movable = (odd <= k % 2 and 0 <= j <= k//2
                   and abs(even_part - 2*k*j) <= 2*min(j, k//2-j))
        choices = open_sizes[child]
        if movable and choices & finish[odd]:
            choices |= 1 << (stride*odd)
        before[child] = open_sizes[p]
        options[child] = choices
        merged = 0
        for r in _positions(choices):
            merged |= before[child] << r
        open_sizes[p] = merged & mask
        if not open_sizes[p]:
            return None
    if not open_sizes[0] & finish[-1]:
        return None
    pending = {0: next(_positions(open_sizes[0] & finish[-1]))}
    owner = {0: 0}
    blocks = [[0]]
    # Same order as the root traversal, opposite to the merges at each vertex.
    for child in order[1:]:
        p = parent[child]
        total = pending[p]
        x = next(r for r in _positions(options[child])
                 if r < total and before[child] & (1 << (total-r)))
        pending[p] -= x
        if x % stride:
            owner[child] = owner[p]
            pending[child] = x
        else:
            owner[child] = len(blocks)
            pending[child] = next(_positions(open_sizes[child] & finish[x // stride]))
            blocks.append([])
        blocks[owner[child]].append(child)
    assert len(blocks) == (k+1)//2 and all(r == 1 for r in pending.values())
    return blocks


def _ceil(a, b):
    return (a + b - 1) // b


def _pairs(b, c, ordinary_slack):
    """Slot lists for long, short, and ordinary blocks, in that order."""
    if not b:
        return [], [], [(i, i) for i in range(c)]
    if c <= b:
        starts = [2*i + _ceil((i+1)*c, b) for i in range(b)]
        ordinary = [i + 2*(i*b//c) for i in range(c)]
    else:
        eps = 1
        ordinary = [i + 2*_ceil(i*b, c) for i in range(c)]
        t = next((i for i, u in enumerate(ordinary) if ordinary_slack[i] < u), c)
        if (0 < t < c and ordinary[t]-ordinary[t-1] == 3
                and ordinary_slack[t] == ordinary[t]-1):
            eps = 0
            ordinary = [i + 2*_ceil((i+1)*b, c) for i in range(c)]
        starts = [2*i + i*c//b + eps for i in range(b)]
    return ([(p, p+1) for p in starts], [(p+1, p) for p in starts],
            [(i, i) for i in ordinary])


def _walk(adj, vertices, root, avoid=None):
    dist, parent = {root: 0}, {root: None}
    queue = deque([root])
    while queue:
        x = queue.popleft()
        for y in adj[x]:
            if y != avoid and y in vertices and y not in dist:
                dist[y] = dist[x] + 1
                parent[y] = x
                queue.append(y)
    return dist, parent


def _path(parent, end):
    result = []
    while end is not None:
        result.append(end)
        end = parent[end]
    return result[::-1]


def _diameter(adj, block, targets):
    first, _ = _walk(adj, block, min(targets))
    a = max(targets, key=first.__getitem__)
    da, parent = _walk(adj, block, a)
    b = max(targets, key=da.__getitem__)
    return _path(parent, b)


def _center(adj, block, targets, radius):
    path = _diameter(adj, block, targets)
    assert len(path)-1 <= 2*radius
    return path[len(path)//2]


def _local(adj, block, path, R, low, spare):
    """Construct the local cover as in note 33, section 1."""
    D = len(path)-1
    if D <= 2*R:
        return {R: path[D//2]}
    a, b = path[0], path[-1]
    da, _ = _walk(adj, block, a)
    db, _ = _walk(adj, block, b)
    if all(da[v] <= 2*R or db[v] <= 2*low for v in block):
        return {R: path[R], low: path[D-low]}
    if all(db[v] <= 2*R or da[v] <= 2*low for v in block):
        return {R: path[D-R], low: path[low]}
    v = next(v for v in block if min(da[v], db[v]) > 2*R)
    pos = (D + da[v] - db[v]) // 2
    if 2*pos < D:
        path, pos = path[::-1], D-pos
    z, beta = path[pos], D-pos
    X = set(_walk(adj, block, path[pos-1], z)[0])
    Y = set(_walk(adj, block, path[pos+1], z)[0])
    depth, _ = _walk(adj, block, z)
    far = {v for v in block-X-Y if depth[v] > 2*R-beta}
    assert spare is not None and spare >= 2*low-pos and far
    return {low: _center(adj, block, X, low),
            R: _center(adj, block, block-X-far, R),
            spare: _center(adj, block, far, spare)}


def cover_blocks(k, adj, blocks):
    """Size version of note 33 on a full connected partition."""
    if k < 1 or len(adj) != k*k or len(blocks) != (k+1)//2:
        raise ValueError("Incorrect dimensions")
    groups = {2: [], -2: [], 0: []}
    result = {}
    seen = set()
    for part in blocks:
        block = set(part)
        delta = len(block)-2*k
        middle = k % 2 and len(block) == k
        if ((not middle and delta not in groups) or not seen.isdisjoint(block)
                or len(_walk(adj, block, min(block))[0]) != len(block)):
            raise ValueError("Invalid block")
        seen.update(block)
        path = _diameter(adj, block, block)
        if middle:
            if result:
                raise ValueError("More than one middle block")
            result[k//2] = path[len(path)//2]
            continue
        groups[delta].append((k-1-len(path)//2, block, path))
    if len(result) != k % 2 or len(seen) != k*k or len(groups[2]) != len(groups[-2]):
        raise ValueError("Not a full partition")
    for group in groups.values():
        group.sort(key=lambda item: -item[0])
    ordinary = [s for s, _, _ in groups[0]]
    slots = _pairs(len(groups[2]), len(ordinary), ordinary)
    for group, pairs in zip(groups.values(), slots, strict=True):
        t = next((i for i, (j, _) in enumerate(pairs) if group[i][0] < j), len(group))
        for i, (j, low) in enumerate(pairs):
            _, block, path = group[i]
            d = len(group)-i
            spare = pairs[t-d][1] if i >= t and d <= t else None
            balls = _local(adj, block, path, k-1-j, low, spare)
            assert result.keys().isdisjoint(balls)
            result.update(balls)
    return result


def burn_tree(k, adj):
    blocks = partition(k, adj)
    if blocks is None:
        return None
    return cover_blocks(k, adj, blocks)
