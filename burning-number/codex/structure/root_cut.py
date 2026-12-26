"""Construct the cuts of note 51 and the full path test of note 52.

Use adjacency lists for a finite, undirected, unweighted tree. Vertices are
integers 0..n-1. A successful cover maps each used radius to its center.
The implementation only uses standard Python and never enumerates trees.
"""
from collections import deque


def _grow(adj, allowed, sources):
    parent = {v: None for v in sources}
    depth = {v: 0 for v in sources}
    queue = deque(sources)
    while queue:
        v = queue.popleft()
        for w in adj[v]:
            if w in allowed and w not in parent:
                parent[w], depth[w] = v, depth[v]+1
                queue.append(w)
    return parent, depth


def _profile(adj, allowed, root):
    """Diameter from a deepest vertex, fiber sizes and maximum depths."""
    _, dist = _grow(adj, allowed, [root])
    a = max(dist, key=dist.get)
    parent, dist = _grow(adj, allowed, [a])
    b = max(dist, key=dist.get)
    axis = []
    while b is not None:
        axis.append(b)
        b = parent[b]
    axis.reverse()
    proj = {v: i for i, v in enumerate(axis)}
    parent, depth = _grow(adj, allowed, axis)
    height, size = [0]*len(axis), [0]*len(axis)
    for v in parent:
        if parent[v] is not None:
            proj[v] = proj[parent[v]]
        i = proj[v]
        size[i] += 1
        height[i] = max(height[i], depth[v])
    return axis, size, height, proj[root], depth[root]


def _descendants(adj, allowed, parent, root):
    stack = [root]
    while stack:
        x = stack.pop()
        yield x
        stack.extend(v for v in adj[x] if v in allowed and parent[v] == x)


def cut_choices(adj, root, allowed=None):
    """Return a deepest tip and {radius: (center, subtree root)} in note 51.

    The selected subtree is oriented away from root within the induced
    connected tree on allowed. A whole-tree option has subtree root == root.
    """
    if allowed is None:
        allowed = set(range(len(adj)))
    axis, size, height, length, t = _profile(adj, allowed, root)
    q = (length+t)//2
    ans = {}
    start = len(axis)//2
    for r in range(start, min(start+q, (len(allowed)+1)//2)):
        ans[r] = (axis[start], root)
    j = total = 0
    for r in range((length+1)//2):
        w = 2*r+1
        while j < w and j+height[j] < w:
            total += size[j]
            j += 1
        if total >= w:
            ans[r] = (axis[r], axis[j-1])
    assert len(ans) >= q
    return axis[0], ans


def _middle(k, H):
    """Pairs and possible extra radii from note 06, section 5.1."""
    top = k-10*H
    pairs, extra = [], []
    if top < 13*H:
        pairs.extend((x, x+2*H) for x in range(5*H, 7*H))
        pairs.extend((x, x+2*H) for x in range(9*H, top-2*H))
        extra.extend(range(top-2*H, 11*H))
    else:
        low = 5*H
        if (top-low) % 2:
            top -= 1
            extra.append(top)
        while low < top:
            step = 2*H if top-low >= 8*H else (top-low)//2
            pairs.extend((x, x+step) for x in range(low, low+step))
            low += 2*step
    return pairs, extra


def _finish(adj, live, root, k, H, balls):
    axis, _, heights, _, _ = _profile(adj, live, root)
    n = len(axis)
    assert max(heights) <= H
    # At a trial cut e, find the leftmost start of any demand containing
    # e strictly. Starts are i-height[i]. Process positions in one sweep.
    stops = [0]*n
    for i, h in enumerate(heights):
        stops[i-h] = max(stops[i-h], i+h+1)
    first, back = 0, [0]*n
    for e in range(n):
        while first < e and stops[first] <= e:
            first += 1
        back[e] = e-first

    pos = 0

    def move(p, r):
        e = p+2*r+1
        return max(p, e-back[e]) if e < n else e

    def place(r):
        nonlocal pos
        assert r not in balls
        balls[r] = axis[min(n-1, pos+r)]
        pos = move(pos, r)

    def choose(options, after=None):
        def advance(r):
            y = move(pos, r)
            if after is not None:
                y = move(y, after)
            return y-pos-2*r-1  # maximize advancement minus variable width

        chosen = max(options, key=advance)
        place(chosen)
        if after is not None:
            place(after)
        return chosen

    if H == 0:
        for r in range(k):
            place(r)
    else:
        assert k >= 22*H and all(r < 5*H for r in balls)
        pairs, extra = _middle(k, H)
        carry = None
        for x, y in pairs:
            carry = x+y-choose([x, y], carry)
        assert carry >= 9*H
        low = deque(r for r in range(5*H) if r not in balls)
        groups = [list(range(k-10*H+i, k, H)) for i in range(H)]
        for row in groups:
            for _ in range(5):
                row.remove(choose(row[:6], low.popleft() if low else None))
        assert not low
        pairs = []
        for i, row in enumerate(groups):
            base = k-10*H+i
            outer = {base+j*H for j in (0, 1, 8, 9)}
            opts = (base+H, base+8*H) if outer.issubset(row) else (row[0], row[2])
            row.remove(choose(opts, extra.pop() if extra else None))
            pairs.extend([(row[0], row[2]), (row[1], row[3])])
        assert not extra
        pairs.sort(key=lambda xy: xy[1]-xy[0])
        assert pairs[0][1]-pairs[0][0] <= 7*H
        for x, y in pairs:
            carry = x+y-choose([x, y], carry)
        place(carry)
    assert pos >= n and len(balls) == k
    return balls


def burn_near_path(adj, path, k):
    """Run note 52 on one supplied simple path. Return None if inconclusive.

    Contract: adj describes a tree on 1..k**2 vertices, numbered from 0.
    No attempt to optimize the choice of the specified path is made.
    """
    path = list(path)
    live = set(range(len(adj)))
    if not 1 <= len(adj) <= k*k or not path or len(set(path)) != len(path):
        raise ValueError("Expected 1..k**2 vertices and a nonempty simple path")
    if not set(path) <= live or any(v not in adj[u] for u, v in zip(path, path[1:])):
        raise ValueError("Invalid path")
    parent, depth = _grow(adj, live, path)
    if len(parent) != len(adj) or sum(map(len, adj)) != 2*len(adj)-2:
        raise ValueError("Expected a tree")
    balls = {}
    H = k//22
    for v in reversed(parent):
        if depth[v] <= H:
            break
        # A cut may take a different tip at the same maximum depth.
        while v in live:
            if len(balls) >= H//2:
                return None
            x = v
            for _ in range(H):
                x = parent[x]
            block = set(_descendants(adj, live, parent, x))
            _, choices = cut_choices(adj, x, block)
            r = max(choices.keys()-balls.keys())
            balls[r], top = choices[r]
            gone = set(_descendants(adj, live, parent, top))
            assert len(gone) >= 2*r+1 and gone <= block
            live.difference_update(gone)
    return _finish(adj, live, path[0], k, H, balls)
