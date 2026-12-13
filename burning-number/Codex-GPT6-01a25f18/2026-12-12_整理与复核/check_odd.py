"""Independent finite check of the D=2k+1 case. Run with python -B check_odd.py."""
from collections import Counter
from functools import lru_cache
import platform
import networkx as nx


def diameter(tree):
    def farthest(u):
        d = nx.single_source_shortest_path_length(tree, u)
        v = max(d, key=d.get)
        return v, d[v]

    u, _ = farthest(next(iter(tree)))
    return farthest(u)[1]


def find_cover(tree, k, min_radius):
    """Search all ball centers by decreasing radius; keep one witness per residual set."""
    vertices = tuple(tree)
    index = {v: i for i, v in enumerate(vertices)}
    balls = {}
    for v in vertices:
        d = nx.single_source_shortest_path_length(tree, v)
        for r in range(min_radius, k):
            balls[v, r] = sum(1 << index[w] for w in vertices if d[w] <= r)

    @lru_cache(None)
    def visit(r, todo):
        if not todo:
            return ()
        if r < min_radius:
            return None
        choices = {todo & ~balls[v, r]: v for v in vertices}
        for rest in sorted(choices, key=int.bit_count):
            tail = visit(r - 1, rest)
            if tail is not None:
                return ((choices[rest], r),) + tail
        return None

    return visit(k - 1, (1 << len(tree)) - 1)


def validate(tree, k, min_radius, plan):
    if plan is None:
        raise AssertionError((k, sorted(tree.edges())))
    radii = [r for v, r in plan]
    if len(set(radii)) != len(radii) or not all(min_radius <= r < k for r in radii):
        raise AssertionError(plan)
    # Directly spread each fire along edges, without the search bit masks.
    covered = set()
    for v, r in plan:
        reached = {v}
        for _ in range(r):
            reached = reached | {w for u in reached for w in tree[u]}
        covered.update(reached)
    if covered != set(tree):
        raise AssertionError((plan, sorted(tree.edges())))


def main():
    print("Python", platform.python_version(), "NetworkX", nx.__version__)
    print("n range 2..16; D=2k+1; n<=k^2; min_radius=1 if n<k^2")
    counts = Counter()
    total = 0
    for n in range(2, 17):
        for tree in nx.nonisomorphic_trees(n):
            total += 1
            d = diameter(tree)
            k = (d - 1) // 2
            if d != 2 * k + 1 or n > k * k:
                continue
            low = int(n < k * k)
            plan = find_cover(tree, k, low)
            validate(tree, k, low, plan)
            counts[k, low] += 1
    print("nonisomorphic trees scanned:", total)
    for (k, low), value in sorted(counts.items()):
        print("k=%d min_radius=%d checked=%d" % (k, low, value))
    print("validated:", sum(counts.values()))
    if not counts or not any(low == 0 for k, low in counts):
        raise AssertionError("missing boundary cases")


if __name__ == "__main__":
    main()
