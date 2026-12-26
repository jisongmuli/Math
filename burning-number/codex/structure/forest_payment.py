"""Certificates for notes 57-61. Adjacency lists, vertices 0,...,n-1."""
from collections import deque
from typing import NamedTuple

from route_partition import _root


class Blocks(NamedTuple):
    regular: tuple
    middle: tuple = ()


class Groups(NamedTuple):
    regular: tuple
    singles: tuple = ()


ZERO = (0,)*6


def _merge(left, right):
    a, b = (0,)+left[:3], (0,)+right[:3]
    rooted = tuple(max([a[j]]+[a[j-i]+1+b[i] for i in range(1, j+1)])
                   for j in (1, 2, 3))
    free = tuple(max([left[j+1], right[j+1]] +
                     [a[j-i]+1+b[i] for i in range(1, j)])
                 for j in (2, 3, 4))
    return rooted+free


def _price(k, profile, pairs):
    d, three, four = profile[3:]
    if d <= 2*(k-pairs):
        return 1
    return (four+1)//2 + int(four % 2 == 0 and 2*three == d+four)


def _close(k, profile, pairs, reverse):
    price = _price(k, profile, pairs)
    if reverse:
        yield 1, 0, max(0, price-k+1)
    elif price <= k+1:
        yield 1, 0, price-1
    if k > 2*pairs and profile[3] <= 2*pairs:
        yield 0, 1, 0


def find_groups(k, tree, pairs, reverse=False):
    """Use note 60 section 3, or note 61 with reverse=True."""
    if k < 2:
        raise ValueError("k must be at least two")
    parent, order = _root(tree)
    K = pairs
    if not 1 <= K <= k//2:
        raise ValueError('invalid pair count')
    budget = K if reverse else K*(k-1)
    diameter_cap = 2*(k+K-1) if reverse else 2*k+2
    tables = {}

    def put(out, profile, num, odd, cost, cuts):
        if num > K or odd > k-2*K or cost > budget or profile[3] > diameter_cap:
            return
        key = profile, num, odd
        if key not in out or out[key][0] > cost:
            out[key] = (cost, cuts)

    for v in reversed(order):
        tab = {(ZERO, 0, 0): (0, ())}
        for w in tree[v]:
            if parent[w] != v:
                continue
            child = tables.pop(w)
            out = {}
            for (a, r, z), (ca, ea) in tab.items():
                for (b, t, h), (cb, eb) in child.items():
                    if r+t > K or z+h > k-2*K or ca+cb > budget:
                        continue
                    cuts = ea+eb
                    put(out, _merge(a, b), r+t, z+h, ca+cb, cuts)
                    for dr, dz, dc in _close(k, b, K, reverse):
                        put(out, a, r+t+dr, z+h+dz, ca+cb+dc, cuts+((w, dz),))
            tab = out
        if not tab:
            return None
        tables[v] = tab
    for (a, r, z), (ca, ea) in tables[0].items():
        for dr, dz, dc in _close(k, a, K, reverse):
            if r+dr > K or z+dz > k-2*K or ca+dc > budget:
                continue
            roots = dict(ea+((0, dz),))
            parts = {v: [] for v in roots}
            owner = {}
            for v in order:
                owner[v] = v if v in roots else owner[parent[v]]
                parts[owner[v]].append(v)
            return Groups(tuple(tuple(parts[v]) for v in roots if not roots[v]),
                          tuple(tuple(parts[v]) for v in roots if roots[v]))
    return None


def find_blocks(k, tree, reverse=False):
    """Special case in note 59 with at most one middle ball."""
    groups = find_groups(k, tree, k//2, reverse)
    if groups is None:
        return None
    return Blocks(groups.regular, groups.singles[0] if groups.singles else ())


def _finish(k, y, slots, offset, i, high, low, extra):
    if y[i] <= high:
        slots[i] = (high,)
    elif 2*(offset+low)+1 < y[i]:
        slots[i] = high, offset+low
    else:
        assert extra >= 0 and offset+extra >= 2*(offset+low)+1-y[i]
        slots[i] = high, offset+low, offset+extra


def _reverse_allocation(k, cost, y, offset, s, slots):
    """Note 61. One long block can consume any number of unit deficits."""
    K, base = len(cost), k+offset
    longs = [i for i in range(K) if cost[i] > base]
    m = sum(cost[i]-base for i in longs)
    short = sorted((i for i in range(K) if cost[i] < base), key=lambda i: -s[i])[:m]
    normal = sorted(set(range(K))-set(short)-set(longs), key=lambda i: -s[i])
    t = 0
    for i in normal:
        if s[i] < t:
            break
        slots[i] = (k-1-t,)
        t += 1
    c = len(normal)-t
    for w, i in enumerate(reversed(normal[t:])):
        _finish(k, y, slots, offset, i, w+k-K, K-1-w, t-1-2*w)
    h = t
    freed, positions = [], []
    while longs:
        i = min((i for i in longs if s[i] >= h), key=lambda i: cost[i], default=None)
        if i is None:
            break
        longs.remove(i)
        slots[i] = (k-1-h,)
        d = cost[i]-base
        positions.extend(range(h, h+d))
        freed.append(h+d)
        h += d+1
    x = len(freed)
    for j, i in enumerate(sorted(longs, key=lambda i: cost[i])):
        v, d = len(longs)-1-j, cost[i]-base
        extra = freed[x-1-v] if v < x else t-1-2*c-2*(v-x)
        _finish(k, y, slots, offset, i, k-1-h, h+d, extra)
        positions.extend(range(h, h+d))
        h += d+1
    assert h == K-c and len(positions) == m == len(short)
    u = 0
    for i, low in zip(short, positions):
        if s[i] <= low:
            break
        slots[i] = (k-2-low,)
        u += 1
    for w, i in enumerate(reversed(short[u:])):
        low = positions[m-1-w]
        extra = positions[u-1-w] if w < u else t-2-2*c-2*(w-u)
        _finish(k, y, slots, offset, i, k-2-low, low, extra)


def allocate(k, costs, radii, pairs=None, offset=0):
    """Return one tuple of at most three distinct labels per regular block.

    radii are the intrinsic tree radii ceil(diameter/2), not the labels.
    """
    K = k//2 if pairs is None else pairs
    base = k+offset
    if (offset < 0 or K < 1 or 2*(offset+K) > k or len(costs) != len(radii) or len(costs) > K or
            any(c < 1 for c in costs) or
            sum(c-1 for c in costs) > K*(base-1)):
        return None
    n = len(costs)
    cost = list(costs)+[1]*(K-n)
    y = list(radii)+[0]*(K-n)
    s = [k-1-a for a in y]
    slots = [None]*K
    if max(cost) <= base+1:
        _forward_allocation(k, cost, y, offset, s, slots)
    elif sum(max(0, c-base+1) for c in cost) <= K:
        _reverse_allocation(k, cost, y, offset, s, slots)
    else:
        return None
    used = [r for row in slots for r in row]
    assert len(set(used)) == len(used) and all(0 <= r < k for r in used)
    return slots[:n]


def _forward_allocation(k, cost, y, offset, s, slots):
    K, base = len(cost), k+offset
    primary = sorted((i for i in range(K) if cost[i] >= base),
                     key=lambda i: -s[i])
    t = 0
    for i in primary:
        if s[i] < t:
            break
        slots[i] = (k-1-t,)
        t += 1
    longs = deque(i for i in primary[t:] if cost[i] == base+1)
    normal = [i for i in primary[t:] if cost[i] == base]
    short = [i for i in range(K) if cost[i] < base]
    need, deficits = len(longs), {}
    for i in short:
        deficits[i] = min(base-cost[i], need)
        need -= deficits[i]
    assert need == 0
    l, freed = t, []
    while short:
        i = min((i for i in short if s[i] >= l+deficits[i]),
                key=lambda i: deficits[i], default=None)
        if i is None:
            break
        short.remove(i)
        freed.append((i, l))
        l += deficits[i]+1
    short.sort(key=deficits.get)
    x = len(freed)
    raw = {}

    def pair(i, high_index, low):
        assert cost[i] <= base+low-high_index
        raw[i] = (k-1-high_index, low)

    l = t
    for i in [v for v, _ in freed]+short:
        d = deficits[i]
        for j in range(d):
            pair(longs.popleft(), l+j, l+j+1)
        pair(i, l+d, l)
        l += d+1
    for i in normal:
        pair(i, l, l)
        l += 1
    assert l == K and not longs
    for i, low in freed:
        high, b = raw.pop(i)
        assert s[i] >= k-1-high and b == low
        slots[i] = (high,)

    def finish(i, extra):
        high, low = raw.pop(i)
        _finish(k, y, slots, offset, i, high, low, extra)

    # The two parity classes from note 58. The degenerate case uses one.
    if x or any(deficits.values()):
        for v, i in enumerate(reversed(short)):
            finish(i, freed[x-1-v][1] if v < x else t-2-2*(v-x))
    for w, i in enumerate(sorted(raw, key=lambda j: -raw[j][1])):
        finish(i, t-1-2*w)


def _profile(tree, part):
    root = next(iter(part))
    parent, order = {root: None}, [root]
    depth = {root: 0}
    for v in order:
        for w in tree[v]:
            if w in part and w not in parent:
                depth[w] = depth[v]+1
                parent[w] = v
                order.append(w)
    if len(order) != len(part):
        raise ValueError("disconnected block")
    state = {v: ZERO for v in order}
    for w in reversed(order[1:]):
        v = parent[w]
        state[v] = _merge(state[v], state[w])
    return state[root], parent, depth


def _centers(tree, part, parent, depth, left, labels):
    if not left:
        return {}
    if not labels:
        return None
    v = max(left, key=depth.get)
    for r in labels:
        x = v
        for _ in range(min(r, depth[v])):
            x = parent[x]
        hit, queue = {x}, deque([(x, 0)])
        while queue:
            a, d = queue.popleft()
            if d < r:
                for w in tree[a]:
                    if w in part and w not in hit:
                        hit.add(w)
                        queue.append((w, d+1))
        sub = _centers(tree, part, parent, depth, left-hit,
                       tuple(t for t in labels if t != r))
        if sub is not None:
            sub[r] = x
            return sub
    return None


def cover_groups(k, tree, groups, pairs, offset=0):
    """Use labels in two bands plus sorted single-ball assignments (note 60)."""
    if pairs < 1 or offset < 0 or 2*(pairs+offset) > k:
        return None
    _root(tree)
    parts = list(map(set, groups.regular))+list(map(set, groups.singles))
    if not all(parts) or set().union(*parts) != set(range(len(tree))):
        raise ValueError("expected nonempty blocks covering the tree")
    rows = [_profile(tree, part) for part in parts]
    n = len(groups.regular)
    labels = allocate(k, [_price(k, p, pairs) for p, _, _ in rows[:n]],
                      [(p[3]+1)//2 for p, _, _ in rows[:n]], pairs, offset)
    if labels is None:
        return None
    available = list(range(offset))+list(range(offset+pairs, k-pairs))
    singles = sorted(range(n, len(parts)), key=lambda i: -rows[i][0][3])
    if len(singles) > len(available):
        return None
    assigned = {}
    for i, r in zip(singles, reversed(available)):
        if rows[i][0][3] > 2*r:
            return None
        assigned[i] = (r,)
    labels.extend(assigned[i] for i in range(n, len(parts)))
    balls = {}
    for part, (_, parent, depth), row in zip(parts, rows, labels):
        sub = _centers(tree, part, parent, depth, part, row)
        assert sub is not None and not balls.keys() & sub.keys()
        balls.update(sub)
    return balls


def cover_blocks(k, tree, blocks):
    """Cover the blocks from note 59 with at most one middle ball."""
    singles = (blocks.middle,) if blocks.middle else ()
    return cover_groups(k, tree, Groups(blocks.regular, singles), k//2)


def cover_tree(k, tree):
    """Return {radius: center}. None only means this test did not succeed."""
    blocks = find_blocks(k, tree)
    if blocks is None:
        blocks = find_blocks(k, tree, reverse=True)
    return None if blocks is None else cover_blocks(k, tree, blocks)
