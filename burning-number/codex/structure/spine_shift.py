"""Construct the labeling in note 47 for one fixed spine and list of costs.

plan(k, n, arms) takes a spine on 0,...,n-1 and pairs (position, cost).
It returns (axis_centers, satellites, shift). The first dictionary maps
radii to actual spine positions. In the order of arms, satellites contains
(radius, covered_prefix): give this radius all points beyond that depth.
The caller supplies costs satisfying the diameter condition in note 47.
"""


def plan(k, n, arms):
    m = len(arms)
    if not (m and k >= 13*m and n >= 1 and n+sum(c for _, c in arms) <= k*k
            and all(0 <= x < n and 22*m-1 <= c <= 2*k-1 for x, c in arms)):
        raise ValueError("Spine or costs outside note 47")
    left, right, inner = [], [], []
    for i, (pos, _) in enumerate(arms):
        group = left if pos < 2*m else right if n-1-pos < 2*m else inner
        group.append(i)

    def reserve(order):
        taken = {}
        busy = set()
        for i in order:
            r = (arms[i][1]-1)//2
            while r in busy:
                r -= 1
            assert r >= 10*m
            taken[i] = r
            busy.add(r)
        return taken

    by_arm = reserve(inner+left+right)
    deficits = [c-2*by_arm[i]-1 for i, (_, c) in enumerate(arms)]
    a = max([0]+[deficits[i]-arms[i][0] for i in left])
    b = max([0]+[deficits[i]-(n-1-arms[i][0]) for i in right])
    single = sorted(set(range(10*m, k))-set(by_arm.values()))
    capacity = k*k-sum(2*r+1 for r in by_arm.values())
    extra = capacity-n-a-b
    assert extra >= 0
    split = min([n-1]+[arms[i][0] for i in right])
    virtual = [a+x+(extra if x >= split and right else 0) for x, _ in arms]

    # Greedily place the slots for the unsplit pairs. Each is 20m points.
    slots = []
    cursor = 2*(3*m-1)+1
    pairs_left = 5*m-1
    while pairs_left:
        if any(cursor <= virtual[i] < cursor+28*m for i in inner):
            r = single.pop()
            slots.append(r)
            cursor += 2*r+1
        else:
            slots.append(None)
            pairs_left -= 1
            cursor += 20*m
    slots.extend(single)

    def intervals(t):
        x = 3*m-1+t
        partner = 10*m-1-x
        small = (r for r in range(5*m) if r != min(x, partner))
        sequence = [x]
        for r in slots:
            if r is None:
                u = next(small)
                sequence.extend([u, 10*m-1-u])
            else:
                sequence.append(r)
        sequence.append(partner)
        assert len(sequence) == len(set(sequence)) == k-m
        start = 0
        centers = {}
        for r in sequence:
            centers[r] = start+r
            start += 2*r+1
        assert start == capacity
        return centers

    # Search only the common translation, never tree orders.
    for shift in range(4*m+1):
        centers = intervals(shift)
        reach = [max(r-abs(x-y) for r, y in centers.items()) for x in virtual]
        order = sorted(inner, key=reach.__getitem__)
        if all(reach[i] >= 2*j-1 for j, i in enumerate(order, 1)):
            break
    else:
        raise AssertionError("No valid endpoint shift")

    new = reserve(order)
    assert set(new.values()) == {by_arm[i] for i in inner}
    by_arm.update(new)

    def project(y):
        z = y-a
        if z >= split:
            z = max(split, z-extra)
        return min(n-1, max(0, z))

    actual = {r: project(y) for r, y in centers.items()}
    tasks = []
    for i, (x, c) in enumerate(arms):
        r = by_arm[i]
        paid = max(s-abs(x-y) for s, y in actual.items())
        assert paid >= c-2*r-1
        tasks.append((r, paid))
    return actual, tasks, shift
