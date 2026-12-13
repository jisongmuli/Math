"""Independent finite checks of index ranges in notes 02 to 04."""
from itertools import chain


def check_assignments(k, singles, pairs, supplements, reserved):
    used = list(chain(singles, chain.from_iterable(pairs), supplements, reserved))
    assert len(used) == len(set(used))
    assert all(0 <= r < k for r in used)
    for small, large in pairs:
        assert small < large and 2 * large >= k - 1 and small + large >= k - 1


def verify(m, t, counts):
    N = m - t
    k = 2 * m + 1
    R = lambda j: k - 1 - j
    check_assignments(k, [R(j) for j in range(t)],
                      [(j + 1, R(j)) for j in range(t, m)],
                      range(t), [t])
    counts[0] += 1
    if not (0 < t < m):
        return
    k = 2 * m
    for a in range(t - 1, m):
        singles = [R(a)] + [R(i) for i in range(t - 1)]
        pairs = [(j, R(j - int(j <= a))) for j in range(t, m)]
        check_assignments(k, singles, pairs, range(t), [])
        counts[1] += 1
    for f in range(min(t, N) + 1):
        extra = list(range(t - f, t))
        for ell in range(N - f):
            q = t - 1 - 2 * (f + ell)
            if q >= 0:
                assert 0 <= q <= t - f - 1 - ell
                extra.append(t - f - 1 - ell)
        assert len(extra) == len(set(extra))
        counts[2] += 1
    for b in range(t + 1, N + 1):
        assert (m + 1 - b) * (2 * b - 1) - 2 * t * (N - 1) >= m + t
        counts[3] += 1
    if N >= t - 1 or N == 1:
        for r in range(1, min(N, t) + 1):
            u = t - r + 1
            for b in range(r, N + 1):
                if r == 1 and b == N:
                    # Tie-breaking puts t trees of maximal cost in the prefix.
                    assert (4*t+1)*t + 1 + 2*(N+1)*t > 2*t*(N-1)
                else:
                    assert (N-b+r) * (2*(b+1)*u+1) > 2*t*(m-r)
                counts[4] += 1
        return
    assert 2 <= N <= t - 2
    Q = set(range(t - 3, -1, -2))
    A = set(range(t)) - Q
    C = sum(x + 1 for x in A)
    assert C == t*(t+1)//2 - (t-1)**2//4
    assert 2*m - 2 - C <= 3
    for use_prefix in [False, True]:
        h = int(use_prefix)
        singles = [R(i) for i in range(t - h)]
        pairs = [(j + 1 - h, R(j - h)) for j in range(t, m - 1 + h)]
        reserved = [m] + sorted(A) + ([] if h else [t])
        check_assignments(k, singles, pairs, Q, reserved)
        assert len(singles) + len(pairs) + 1 == m
        for i, (small, big) in enumerate(reversed(pairs)):
            q = 2*k - 2*big - 1 - (k - t)
            assert q == t - 3 - 2*i and (q < 0 or q in Q)
        counts[5] += 1
    for r in range(1, N + 1):
        u = t + 1 - r
        for b in range(r, N + 1):
            assert (N-b+r) * (2*(b+1)*u+1) >= 4*t+1
            counts[6] += 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python without -O.")
    counts = [0] * 7
    for m in range(1, 101):
        for t in range(m + 1):
            verify(m, t, counts)
    print("All m = 1..100 and t = 0..m")
    for label, count in zip(["odd shifts", "even shifts", "supplement ranks",
                             "Hall deficiency", "graded obstruction",
                             "single-tree extraction", "remaining lower bounds"], counts):
        print(label, count)
    print("PASS")
