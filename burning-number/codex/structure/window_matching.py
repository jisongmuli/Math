"""Constructive interval matching and the odd exception in notes 54-55."""
from collections import deque
from typing import NamedTuple


class Matching(NamedTuple):
    pairs: dict  # higher value -> lower value
    tight: frozenset  # a Hall witness; empty if all higher values are used


def window_matching(values, lower, upper):
    """Assign disjoint pairs across floor(upper/2) with sums in the window."""
    values = tuple(values)
    A = set(values)
    if not A or len(A) != len(values) or not 0 < min(A) <= max(A) < lower <= upper:
        raise ValueError("expected distinct positive integers below the window")
    g = upper//2
    high = {x for x in A if x > g}
    low = sorted(A-high)
    pairs = {}
    i = 0
    for h in sorted(high, reverse=True):
        while i < len(low) and h+low[i] < lower:
            i += 1
        if i < len(low) and h+low[i] <= upper:
            pairs[h] = low[i]
            i += 1
    # Alternating reachability, including each reached high's own mate.
    reached = high-pairs.keys()
    queue = deque(reached)
    reverse = {v: u for u, v in pairs.items()}
    small = set()
    while queue:
        h = queue.popleft()
        for v in low:
            if v not in small and lower <= h+v <= upper:
                small.add(v)
                mate = reverse[v]  # a free neighbor would augment the matching
                if mate not in reached:
                    reached.add(mate)
                    queue.append(mate)
    assert len(high)-len(reached)+len(small) == len(pairs)
    return Matching(pairs, frozenset(reached))


def equal_pairs(values, n, t):
    """Note 55. None certifies the arithmetic obstruction, not failure to burn."""
    N = len(values)
    L = (n+1)//2-1
    g = L-N+t-1
    G = n-2*N-3+2*t
    w = 2*g-L
    high = {v for v in values if v > g}
    if not (2 <= t <= N//2 and len(high) >= t and g >= 1 and w >= t):
        raise ValueError("outside the hypotheses of note 55")
    matching, J = window_matching(values, L, G)
    if len(matching) >= t:
        return tuple(sorted(matching.items())[:t])
    assert n % 2 and len(matching) == t-1 and J
    lo, hi = min(J), max(J)
    assert hi-lo+1 == len(J)
    lower = sorted(v for v in high if v < lo)
    upper = sorted(v for v in high if v > hi)
    outer = [(v, L-v) for v in upper]
    if lo-g-1 > len(lower):
        miss = next(v for v in range(g+1, lo) if v not in high)
        inner = [(v, matching[v]) for v in J if v in matching]
        return tuple(inner+outer+[(v, 2*g-v) for v in lower]+[(g, 2*g-miss)])
    x = sorted(g-v for v in values if L-hi <= v <= g)
    assert len(x) == t-len(outer)
    pairs = outer+[(g+max(i+1, u-w), g-u) for i, u in enumerate(x)]
    if sum(a+b for a, b in pairs) <= t*G:
        return tuple(pairs)
    # The lowest 2t values outside [1, L-max(values)-1] are already too costly.
    assert not upper
    eligible = sorted(v for v in values if v >= L-hi)
    assert len(eligible) >= 2*t and sum(eligible[:2*t]) > t*G
    return None
