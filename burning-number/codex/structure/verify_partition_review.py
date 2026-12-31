"""Selected algebra and fixed geometric witnesses for the partition review.

Requires z3-solver. No enumeration of k or of trees. The combinatorial arguments
and the scope of the counterexamples are in the accompanying review.
"""
from collections import deque

from z3 import And, If, Ints, Not, Solver, sat, unsat


def check(label, hypotheses, *claims):
    solver = Solver()
    solver.set(timeout=10000)
    solver.add(*hypotheses)
    assert solver.check() == sat, (label, "empty or unknown hypotheses")
    solver.add(Not(And(*claims)))
    assert solver.check() == unsat, label
    print("OK", label)


def formulas():
    p, a, k, B, L, t, c, g, j, l, R, r, y, s, n, e, S, u, v = Ints(
        "p a k B L t c g j l R r y s n e S u v")
    common = [p >= 1, a >= 0, a <= 1, k == 2*p+a, B == k+a, L == 2*B-2]
    # Keep a symbolic distinction between the two parities.
    for parity in (0, 1):
        case = common+[a == parity]
        tag = "even" if parity == 0 else "odd"
        check(tag+" threshold", case, 2*p*B == k*k-a, p*L == k*k-k)
        check(tag+" hub tree", case+[p >= 2],
              3*(p-2)+1+(p-1)*(L-1)+L+4+a == k*k,
              (p-1)*L > 0, 4+a < L, 2 < L,
              (2*k-1)+(2*(1+a)+1) == L+4,
              (2*k-3)+(2*a+1) == L)
        check(tag+" path forest", case+[p >= 3],
              (p-3)*(2*B)+2*(2*B+1)+(2*B-2+a) == k*k,
              2*B+1 > 2*k-1, 2*B-2+a >= L, 2*B-2+a >= 2*k*a,
              2*(p-3)+6+2+a == k+2)
    check("shifted indices", common+[0 <= j, j < p, 0 <= l, l < p,
          R == k-1-j, r == a+l, s == k-1-y],
          R > r, R+r+1 == B+l-j, 2*r+1-y-a == s+2-2*(p-l))
    check("designated last ordinary block", [c >= 1, j >= 1, l >= 0],
          t-1-2*j <= t-3, t-1-2*c-2*l <= t-3, t-2-2*c-2*l <= t-3)
    # c and g are the remaining final ordinary count and the combined
    # length of designated long groups after moving one block to the front.
    for tail in (0, 1):
        discount = 1-tail
        check("moved ordinary, tail flag "+str(tail), [c >= tail, g >= 0,
              (c >= 1) if tail else And(c == 0, g >= 2), s <= -1],
              s+2-2*(1+tail)-discount <= -2, -2*c-2*g <= -2,
              -1-2*c-discount <= -2)
    mixed = [0 <= a, a <= 1, u >= 0, v >= 0, u+v <= e, 2*S >= e-1-a]
    check("odd path, negative slack", mixed+[S < 0], S == -1, a == 1, e == 0)
    check("odd path, zero slack", mixed+[S == 0], e <= 1+a)
    check("odd path, two conflicting columns", mixed+[S == 1, a == 1,
          u >= 2, v >= 1], u-1+v <= 3, If(u-1 < v, u-1, v) == 1)


def hub_witness(k):
    """Check a fixed instance using explicit paths and original distances."""
    assert k >= 4
    p, a = divmod(k, 2)
    L = 2*(k+a)-2
    tree = []

    def add(parent):
        x = len(tree)
        tree.append([])
        if parent is not None:
            tree[parent].append(x)
            tree[x].append(parent)
        return x

    def arm(parent, length):
        row = []
        for _ in range(length):
            parent = add(parent)
            row.append(parent)
        return row

    hubs = [add(None)]
    links = []
    while len(hubs) < p-1:
        x, y, z = arm(hubs[-1], 3)
        hubs.append(z)
        links.append([x, y])
    legs = [arm(v, L-1) for v in hubs]
    front = arm(hubs[0], L)
    back = arm(hubs[-1], 4+a)
    assert len(tree) == k*k
    assert {v for v, adj in enumerate(tree) if len(adj) >= 3} == set(hubs)
    paths = [leg[::-1]+[v] for v, leg in zip(hubs, legs)]
    disjoint = paths+[front]
    assert all(len(path) == L for path in disjoint)
    assert len(set().union(*disjoint)) == p*L
    seeds = [set(path+tree[v]) for path, v in zip(paths, hubs)]
    assert sum(map(len, seeds)) == len(set().union(*seeds))
    remaining = set(range(len(tree)))-set(hubs)
    while remaining:
        queue = [remaining.pop()]
        for u in queue:
            for v in tree[u]:
                if v in remaining:
                    remaining.remove(v)
                    queue.append(v)
        assert len(queue) <= L
    rows = [paths[-1]+back[:4], front]+[path+link for path, link in zip(paths, links)]
    balls = {}
    for j, row in enumerate(rows):
        r = k-1-j
        low = a+(1-j if j < 2 else j)
        assert len(row) == 2*(r+low+1)
        assert all(v in tree[u] for u, v in zip(row, row[1:]))
        balls[r], balls[low] = row[r], row[-1-low]
    if a:
        balls[0] = back[-1]
    assert set(balls) == set(range(k))
    covered = set()
    for radius, center in balls.items():
        visits = deque([(center, None, 0)])
        while visits:
            v, parent, d = visits.popleft()
            covered.add(v)
            if d < radius:
                visits.extend((u, v, d+1) for u in tree[v] if u != parent)
    assert len(covered) == k*k
    print("OK fixed hub witness", k, len(covered), "vertices")


if __name__ == "__main__":
    formulas()
    hub_witness(4)  # the two extra arms meet the same hub
    hub_witness(9)  # the zero ball covers the fifth endpoint
