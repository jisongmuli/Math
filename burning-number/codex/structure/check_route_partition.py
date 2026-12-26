"""Fixed structural certificates for notes 40-41. No search over orders."""
from collections import deque
from route_partition import Block, Partition, find_partition, validate


def path(tree, n):
    vertices = tuple(range(len(tree), len(tree)+n))
    tree.extend([] for _ in vertices)
    for u, v in zip(vertices, vertices[1:]):
        connect(tree, u, v)
    return vertices


def connect(tree, u, v):
    tree[u].append(v)
    tree[v].append(u)


def distances(tree, source):
    dist = {source: 0}
    q = deque([source])
    while q:
        x = q.popleft()
        for y in tree[x]:
            if y not in dist:
                q.append(y)
                dist[y] = dist[x]+1
    return dist


def accepted(k, tree):
    assert len(tree) == k*k
    partition = find_partition(k, tree)
    assert partition is not None
    counts = validate(k, tree, partition)
    print(f"n={len(tree)} accepted (main, positive, free, routes)={counts}")
    return partition


def shared_endpoint():
    # Two positive blocks and a negative-negative route with a shared port.
    tree = []
    a, b, c = path(tree, 19), path(tree, 20), path(tree, 19)
    d, e = path(tree, 21), path(tree, 21)
    selected = ((a[-1], b[0]), (b[0], c[9]), (d[10], e[10]))
    for u, v in selected:
        connect(tree, u, v)
    connect(tree, a[7], d[4])
    blocks = (Block("negative", a), Block("flat", b), Block("negative", c),
              Block("positive", d), Block("positive", e))
    assert validate(10, tree, Partition(blocks, selected)) == (5, 2, 0, 2)
    accepted(10, tree)

    # The radius-9 center on the shared endpoint reaches the hole in c.
    ab = a+b
    centers = {0: ab[0], 4: ab[5], 9: ab[19], 5: ab[34],
               1: c[1], 7: c[11], 8: d[8], 2: d[18], 3: e[3], 6: e[14]}
    assert sorted(centers) == list(range(10))
    responsibility = {r: {x for x, d0 in distances(tree, v).items() if d0 <= r}
                      for r, v in centers.items()}
    assert c[3] in responsibility[9] - responsibility[1] - responsibility[7]
    assert e[7] in responsibility[8] - responsibility[3] - responsibility[6]
    assert set.union(*responsibility.values()) == set(range(100))
    print("Shared port: all 10 radii verified by distances.")


def separate_free_block():
    tree = []
    a, b, c = path(tree, 17), path(tree, 16), path(tree, 16)
    root = path(tree, 1)[0]
    for _ in range(14):
        connect(tree, root, path(tree, 1)[0])
    connect(tree, a[8], b[8])
    connect(tree, b[4], c[8])
    connect(tree, c[4], root)
    manual = Partition((Block("positive", a), Block("flat", b),
                        Block("flat", c), Block("free", tuple(range(root, 64)))), ())
    assert validate(8, tree, manual) == (4, 1, 1, 0)
    accepted(8, tree)


def odd_and_obstruction():
    tree = []
    path(tree, 49)
    part = accepted(7, tree)
    assert any(block.kind == "middle" for block in part.blocks)
    tree = [[]]
    tips = []
    for _ in range(5):
        arm = path(tree, 7)
        connect(tree, 0, arm[0])
        tips.append(arm[-1])
    assert len(tree) == 36
    for i, v in enumerate(tips):
        dist = distances(tree, v)
        assert all(dist[w] == 14 for w in tips[i+1:])
    assert find_partition(6, tree) is None
    print("Five mutually distant tips: obstruction verified.")


if __name__ == "__main__":
    shared_endpoint()
    separate_free_block()
    odd_and_obstruction()
