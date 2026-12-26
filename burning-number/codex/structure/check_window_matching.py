"""Check fixed certificates, including the two different exterior cases."""
from window_matching import equal_pairs, window_matching


def verify(values, n, t, expected):
    values = sorted(values)
    L = (n+1)//2-1
    g = L-len(values)+t-1
    G = n-2*len(values)-3+2*t
    matching, J = window_matching(values, L, G)
    if J:
        neighborhood = {v for v in values if v <= g and
                        any(L <= u+v <= G for u in J)}
        assert len(matching) == sum(v > g for v in values)-len(J)+len(neighborhood)
    pairs = equal_pairs(values, n, t)
    assert (pairs is not None) == expected
    if pairs:
        labels = {v for pair in pairs for v in pair}
        assert labels <= set(values) and len(labels) == 2*t and len(pairs) == t
        assert all(u+v >= L and max(u, v) >= g for u, v in pairs)
        assert sum(u+v for u, v in pairs) <= t*G


if __name__ == "__main__":
    band = set(range(1, 21)) | set(range(27, 37))
    verify(band, 115, 5, False)
    verify(band, 116, 5, True)
    # Lower outlier 32, missing 33. Then one higher outlier 42.
    verify(set(range(1, 19)) | set(range(26, 33)) | set(range(34, 39)), 115, 5, True)
    verify(set(range(1, 21)) | set(range(28, 37)) | {42}, 115, 5, True)
    # Sum of downward shifts below and above the threshold.
    verify((band-{27}) | {25}, 115, 5, False)
    verify((band-{27}) | {21}, 115, 5, True)
    print("Interval matching: six fixed certificates passed.")
