"""Construct a high/low assignment under notes 30 (5), 31 (3), or 32 (2).

Input is a list of rows of positive v values (empty rows allowed). Use
assign(rows, R, eta), where R is the number of low radii. The default
R=len(rows), eta=0 gives note 30. Output in original row and item order:
(high radius, [low radius or None for every item]). No search over orders.
"""


def _circle(lengths):
    """Return the row occupying each start in Z/n. Keep edge labels."""
    n = len(lengths)
    if not n or sum(lengths) % n:
        raise ValueError("Need nonempty lengths with sum divisible by n")
    edges = {}  # start -> (end, row)
    for row, d in enumerate(lengths[:-1]):
        used = {end for end, _ in edges.values()}
        free = (z for z in range(n) if z not in used)
        u, v = next(free), next(free)
        c = (u + v - d) % n
        x = (u - d) % n
        ends = [u, v]
        labels = [row]
        starts = [x]
        while x in edges:
            y, label = edges[x]
            ends.append(y)
            labels.append(label)
            x = (c - y) % n
            starts.append(x)
        for x, y, label in zip(starts, ends, labels):
            edges[x] = y, label
    x = next(i for i in range(n) if i not in edges)
    edges[x] = (x + lengths[-1]) % n, n - 1
    assert len({y for y, _ in edges.values()}) == n
    assert all((i + lengths[r]) % n == y for i, (y, r) in edges.items())
    return [edges[i][1] for i in range(n)]


def _prefix(rows, upper, extra):
    n = len(rows)
    lengths = []
    remaining = n * sum(extra[r] for r in rows)
    for r in rows:
        b = min(upper[r], remaining)
        lengths.append(b)
        remaining -= b
    assert not remaining and max(lengths) <= n
    circle = _circle(lengths)
    weight = [-n * extra[rows[j]] for j in circle]
    for i, j in enumerate(circle):
        weight[(i + lengths[j]) % n] += lengths[j]
    start = height = least = 0
    for i, delta in enumerate(weight):
        height += delta
        if height < least:
            start, least = i + 1, height
    return [rows[j] for j in circle[start:] + circle[:start]]


def _order(delay, extra):
    k, s = len(delay), sum(extra)
    if sum(delay) < (k - 1) * (s - 1):
        raise ValueError("The sufficient inequality fails. Feasibility unknown.")
    if not s:
        return list(range(k))
    heavy = [i for i, e in enumerate(extra) if e]
    light = [i for i, e in enumerate(extra) if not e]
    if s == 1:
        return light + heavy
    if max(extra) >= 2:
        tail = [max(heavy, key=extra.__getitem__)]
    else:
        heavy.sort(key=delay.__getitem__)
        h = delay[heavy[0]] + 1
        if h >= s or sum(delay[i] < s - 1 for i in heavy) <= h:
            return light + heavy[::-1]
        tail = heavy[:h]
    selected = set(tail)
    front = [i for i in range(k) if i not in selected]
    upper = [max(0, a - len(tail) + 1) for a in delay]
    return _prefix(front, upper, extra) + tail


def _delayed_order(rows, slack):
    """Note 32. Choose the cap by monotonicity and the cut by interval sums."""
    k = len(rows)
    table = [sorted(row, reverse=True) for row in rows]
    b = [k - 1 - (row[0] if row else 0) for row in table]
    target = max(0, sum(sum(row[1:]) for row in table) // k - slack)
    lo, hi = 0, k - 1
    while lo < hi:
        mid = (lo + hi) // 2
        if sum(min(a, mid) for a in b) < k * target:
            lo = mid + 1
        else:
            hi = mid
    cap = lo
    lengths = [min(a, cap) for a in b]
    maxima = {}
    for row in table:
        for j, v in enumerate(row[1:]):
            maxima[j] = max(maxima.get(j, 0), v)
    early = sum(max(0, cap - (k - 1 - v)) for v in maxima.values())
    excess = sum(lengths) - k * target
    if excess < 0 or early > target + slack:
        raise ValueError("Neither sufficient inequality holds. Feasibility unknown.")
    for i, length in enumerate(lengths):
        removed = min(length, excess)
        lengths[i] -= removed
        excess -= removed
    circle = _circle(lengths)
    # A value v at position p contributes at cuts p-v+1, ..., p (cyclic).
    delta = [0] * (k + 1)
    for p, r in enumerate(circle):
        for v in table[r][1:]:
            left = p - v + 1
            if left < 0:
                delta[k + left] += 1
                left = 0
            delta[left] += 1
            delta[p + 1] -= 1
    active = 0
    for cut in range(k):
        active += delta[cut]
        if active <= target + slack:
            return circle[cut:] + circle[:cut]
    raise AssertionError("No cut at or below the guaranteed bound")


def assign(rows, R=None, eta=0):
    """Supply a certificate. A low radius of 0 is distinct from None."""
    h = len(rows)
    if R is None:
        R = h
    if h < 1 or eta not in (0, 1) or not isinstance(R, int) or R + eta < h:
        raise ValueError("Invalid table dimensions")
    if any(not isinstance(v, int) or not 1 <= v < h for row in rows for v in row):
        raise ValueError("Row entries must be integers in [1, h-1]")
    delay = [h - 1 - min(row, default=0) for row in rows]
    extra = [max(0, len(row) - 1) for row in rows]
    slack = R + eta - h
    for i, e in enumerate(extra):
        removed = min(e, slack)
        extra[i] -= removed
        slack -= removed
    if sum(delay) >= (h - 1) * (sum(extra) - 1):
        order = _order(delay, extra)
    else:
        order = _delayed_order(rows, R + eta - h)
    assert sorted(order) == list(range(h))
    result = [None] * h
    tasks = []
    for ell, i in enumerate(order):
        result[i] = (R + ell, [None] * len(rows[i]))
        tasks.extend((v - ell - eta, i, j) for j, v in enumerate(rows[i]) if v > ell)
    for rank, (need, i, j) in enumerate(sorted(tasks, reverse=True)):
        low = R - 1 - rank
        assert low >= need >= 0
        result[i][1][j] = low
    return result
