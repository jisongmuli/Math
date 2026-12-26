"""Direct distance checks of the constructions. No order-by-order search."""
from collections import deque
from root_cut import cut_choices, burn_near_path


def path(n):
    tree = [[]]
    extend(tree, 0, n-1)
    return tree


def extend(tree, x, length):
    for _ in range(length):
        tree[x].append(len(tree))
        tree.append([x])
        x = len(tree)-1
    return x


def depths(tree, start, limit=None, blocked=None):
    d = {start: 0}
    queue = deque([start])
    while queue:
        v = queue.popleft()
        if limit is not None and d[v] >= limit:
            continue
        for x in tree[v]:
            if x != blocked and x not in d:
                queue.append(x)
                d[x] = d[v]+1
    return d


def check_choices(tree, root):
    tip, options = cut_choices(tree, root)
    d = depths(tree, root)
    h = max(d.values())
    assert d[tip] == h and len(options) >= h//2
    for r, (center, top) in options.items():
        blocked = next((v for v in tree[top] if d[v] < d[top]), None)
        cut = depths(tree, top, blocked=blocked).keys()
        assert tip in cut and len(cut) >= 2*r+1 and 0 <= r < h+h//2
        assert cut <= depths(tree, center, limit=r).keys()
        # The j-th deepest deleted vertex must have depth at least h+1-j.
        ranked = sorted((d[v] for v in cut), reverse=True)
        assert all(level >= h-i for i, level in enumerate(ranked[:2*r+1]))
    return options


def check_cover(tree, main, k):
    result = burn_near_path(tree, main, k)
    assert result is not None and set(result) == set(range(k))
    union = set()
    for r, v in result.items():
        union.update(depths(tree, v, limit=r))
    assert len(union) == len(tree)


def square(k, deep, shallow):
    total = sum(deep)+sum(shallow)
    n = k*k-total
    tree = path(n)
    for i, length in enumerate(deep+shallow):
        extend(tree, (i+1)*n//(len(deep)+len(shallow)+1), length)
    assert len(tree) == k*k
    check_cover(tree, range(n), k)


if __name__ == "__main__":
    # The sharp path with its root one edge away from an endpoint.
    assert set(check_choices(path(42), 1)) == set(range(20))
    fork = path(65)
    root = extend(fork, 32, 7)
    extend(fork, 4, 3)
    extend(fork, 11, 9)
    extend(fork, 43, 8)
    check_choices(fork, root)
    star = path(1)
    for length in (24, 24, 24, 11, 8, 3):
        extend(star, 0, length)
    check_choices(star, 0)

    check_cover(path(49), range(49), 7)
    square(176, [9, 9, 9, 9], [8, 7, 2]*7)
    square(203, [18, 10], [1, 5, 9]*21)
    square(191, [20], [3, 2, 8]*12)
    # A tie inside a deep branch. Cutting a different deepest leaf first
    # must not leave a previously visited surviving leaf unprocessed.
    n = 176**2-17
    t = path(n)
    x = extend(t, n//2, 1)
    extend(t, x, 8)
    extend(t, x, 8)
    check_cover(t, range(n), 176)
    # A fixed tree outside the test: inconclusive does not imply failure.
    many = path(400)
    for x in (50, 100, 200, 300):
        extend(many, x, 40)
    assert burn_near_path(many, range(400), 88) is None
    print("Notes 51-52: 3 rooted examples, 5 complete covers, 1 inconclusive.")
