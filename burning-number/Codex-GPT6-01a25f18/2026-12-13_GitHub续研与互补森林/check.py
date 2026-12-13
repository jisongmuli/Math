"""Run with python check.py. Only the examples use this verifier."""
from itertools import combinations


class Tree:
    def __init__(self, length):
        self.parent = [-1] + list(range(length))

    def grow(self, root, length):
        for _ in range(length):
            self.parent.append(root)
            root = len(self.parent) - 1
        return root

    def prepare(self):
        n = len(self.parent)
        degree = [0] * n
        paths = [0] * n
        for x, p in enumerate(self.parent[1:], 1):
            degree[p] += 1
            degree[x] += 1
            paths[x] = paths[p] | (1 << x)
        self.leaves = [i for i in range(n) if degree[i] == 1]
        self.path = [[a ^ b for b in paths] for a in paths]
        self.dist = [[e.bit_count() for e in row] for row in self.path]

    def M(self, b):
        # A maximal subtree can be extended to original leaves, then filled
        # to b original leaves if that many exist. No fixed diameter assumed.
        best = 0
        for sel in combinations(self.leaves, min(b, len(self.leaves))):
            union = 0
            for v in sel[1:]:
                union |= self.path[sel[0]][v]
            best = max(best, union.bit_count())
        return best

    def missed(self, balls):
        return [v for v, row in enumerate(self.dist)
                if all(row[c] > r for r, c in balls)]


def boundary(k):
    d = 2 * k - 2
    tree = Tree(d)
    marked = [0, d]
    for i in range(2, d, 2):
        marked.append(tree.grow(i, 1))
    tree.prepare()
    assert sorted(marked) == tree.leaves
    stats = [tree.M(b) for b in (2, 4, 5, 6)]
    assert stats == [d, d + 2, d + 3, d + 4]
    caps = [max(sum(row[v] <= r for v in marked) for row in tree.dist)
            for r in range(k)]
    assert caps == [1] + list(range(1, k - 1)) + [k]
    assert sum(caps) < k * (k // 2)
    print(f"k={k:2} n_each={len(tree.parent):2} [D,M4,M5,M6]={stats}",
          f"capacity={sum(caps)} marks={k * (k // 2)}")


def ranked():
    k, d, h = 14, 22, 3
    tree = Tree(d)
    for x in [4, 18]:
        root = tree.grow(x, 2)
        tree.grow(root, 1)
        tree.grow(root, 1)
    for x in [6, 16]:
        tree.grow(x, 3)
    tree.prepare()
    stats = [tree.M(b) for b in (2, 4, 5, 6)]
    assert stats == [22, 28, 31, 34]
    print(f"ranked k={k} n_each={len(tree.parent)} [D,M4,M5,M6]={stats}")
    used = []
    costs = {}
    for j in range(k // 2):
        R = k - 1 - j
        if j < h:
            balls = [(R, d // 2)]
        else:
            balls = [(j, j), (R, d - R)]
            missed = tree.missed(balls)
            mirror = tree.missed([(j, d - j), (R, R)])
            if missed and mirror:
                cost, center = min((max(row[v] for v in pts), c)
                                   for pts in [missed, mirror]
                                   for c, row in enumerate(tree.dist))
                costs[j] = cost
                if tree.missed(balls + [(cost, center)]):
                    balls = [(j, d - j), (R, R)]
                balls.append((cost, center))
        assert not tree.missed(balls)
        used.extend(r for r, _ in balls)
        print(f"  copy {j+1}: (radius,center)={balls}")
    assert costs == {3: 1, 4: 0}
    assert len(set(used)) == len(used) and set(used) <= set(range(k))
    print("  costs", costs, "unused", sorted(set(range(k)) - set(used)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python without -O so assertions are active.")
    ranked()
    for k in range(6, 22, 2):
        boundary(k)
    print("PASS")
