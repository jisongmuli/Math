"""Verify note 47 by constructing actual trees and checking every vertex."""
from collections import deque
from spine_shift import plan


def distances(adj, x):
    d = {x: 0}
    queue = deque([x])
    while queue:
        v = queue.popleft()
        for w in adj[v]:
            if w not in d:
                d[w] = d[v]+1
                queue.append(w)
    return d


def middle(adj, targets, r):
    if not targets:
        return None
    a = max(targets, key=distances(adj, next(iter(targets))).get)
    dist = distances(adj, a)
    b = max(targets, key=dist.get)
    assert dist[b] <= 2*r
    for _ in range(dist[b]//2):
        b = min(adj[b], key=dist.get)
    return b


def verify(k, positions, costs, with_forks=False):
    # A fork replaces two edges of the main path by two unit side edges.
    # Thus its depth plus twice the maximum sideways distance stays fixed.
    n = k*k-sum(costs)
    arms = list(zip(positions, costs))
    balls, tasks, shift = plan(k, n, arms)
    adj = [[] for _ in range(n)]
    for i in range(1, n):
        adj[i].append(i-1)
        adj[i-1].append(i)

    def extend(x):
        y = len(adj)
        adj.append([x])
        adj[x].append(y)
        return y

    tails = []
    for j, ((x, cost), (radius, paid)) in enumerate(zip(arms, tasks)):
        fork = with_forks and j % 2 == 0
        chain = [x]
        for _ in range(cost-2*fork):
            chain.append(extend(chain[-1]))
        branch = {v: depth for depth, v in enumerate(chain)}
        if fork:
            for i in (cost//3, cost//2):
                branch[extend(chain[i])] = i+1
        tails.append((radius, {v for v, depth in branch.items() if depth > paid}))

    assert len(adj) == k*k
    for r, targets in tails:
        center = middle(adj, targets, r)
        assert r not in balls
        if center is not None:
            balls[r] = center
    covered = set()
    for r, center in balls.items():
        assert 0 <= r < k
        covered.update(v for v, d in distances(adj, center).items() if d <= r)
    assert len(covered) == len(adj)
    print(f"{k*k} vertices, {len(arms)} arms, shift {shift}: all covered")
    return shift


# First seam of the unshifted row is between 21 and 22.
assert verify(52, [21, 22, 22, 22], [88]*4, True) > 0
verify(65, [0, 1, 200, 200, 65*65-sum([110, 111, 124, 128, 120])-1],
       [110, 111, 124, 128, 120], True)
verify(39, [0, 360, 39*39-3*77-1], [77]*3)
verify(27, [12, 13], [43, 53])
