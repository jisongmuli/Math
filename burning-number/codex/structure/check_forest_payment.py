"""Fixed geometric examples, not a search over tree orders."""
from collections import deque
from forest_payment import (Blocks, Groups, allocate, find_blocks, cover_blocks,
                            cover_tree, find_groups, cover_groups)


def tree_of_blocks(shapes):
    # Each tuple gives the lengths from one central vertex to all tips.
    tree = []
    blocks = []

    def add(parent):
        new = len(tree)
        tree.append([])
        if parent is not None:
            tree[parent].append(new)
            tree[new].append(parent)
        return new

    for lengths in shapes:
        root = add(blocks[-1][-1] if blocks else None)
        for length in lengths:
            x = root
            for _ in range(length):
                x = add(x)
        blocks.append(tuple(range(root, len(tree))))
    return tree, tuple(blocks)


def verify(tree, k, cover):
    assert cover is not None
    union = set()
    for r, x in cover.items():
        assert 0 <= r < k
        dist = {x: 0}
        queue = deque([x])
        while queue:
            v = queue.popleft()
            if dist[v] >= r:
                continue
            for w in tree[v]:
                if w not in dist:
                    dist[w] = dist[v]+1
                    queue.append(w)
        union.update(dist)
    assert len(union) == len(tree)
    print(len(tree), "vertices covered by", len(cover), "of", k, "balls")


if __name__ == "__main__":
    # Two short blocks absorb respectively two and three excess units.
    tree, parts = tree_of_blocks([(27,), (25,)]+[(33,)]*5+[(31,)])
    assert len(tree) == 16**2
    verify(tree, 16, cover_blocks(16, tree, Blocks(parts)))
    # Diameter witness for the four-point discount, including three tips.
    tree, parts = tree_of_blocks([(9, 8, 7), (23,), (23,), (23,), (22,), (23,)])
    assert len(tree) == 12**2
    verify(tree, 12, cover_blocks(12, tree, Blocks(parts)))
    # Five equal tripods: a donated radius is genuinely needed at the end.
    tree, parts = tree_of_blocks([(7, 6, 6)]*5)
    verify(tree, 10, cover_blocks(10, tree, Blocks(parts)))
    # Odd round and a separate central label, plus a large free block.
    tree, parts = tree_of_blocks([(1,)*17, (19,), (19,), (13,), (8,)])
    verify(tree, 9, cover_blocks(9, tree, Blocks(parts[:-1], parts[-1])))
    # Dynamic programming with no given cut edges.
    tree, _ = tree_of_blocks([(4, 3, 2), (10, 5), (8, 6), (7, 7), (7,)])
    verify(tree, 9, cover_tree(9, tree))
    line, _ = tree_of_blocks([(63,)])
    verify(line, 8, cover_tree(8, line))
    spaced, _ = tree_of_blocks([(9,)*7])
    assert find_blocks(8, spaced) is None
    # Full-width translated bands plus four individual blocks.
    tree, parts = tree_of_blocks([(n-1,) for n in (38, 38, 38, 32, 34, 36, 19, 17, 3, 1)])
    assert len(tree) == 16**2
    verify(tree, 16, cover_groups(16, tree, Groups(parts[:6], parts[6:]), 6, 2))
    tree, _ = tree_of_blocks([(11,), (11,), (4,), (4,)])
    groups = find_groups(6, tree, 2)
    assert groups is not None and len(groups.singles) == 2
    verify(tree, 6, cover_groups(6, tree, groups, 2))
    # Minimum eligible deficit first. A mere sort by block size is not used.
    labels = allocate(20, [21]*6+[19, 17, 18, 20], [21]*6+[13, 13, 16, 19])
    assert labels is not None and len(labels) == 10
    # Note 61: two different long blocks. The second instance releases
    # labels at both long and short positions and needs supplementary balls.
    for shapes in ([(n-1,) for n in (38, 36, 32, 30, 30, 30, 30, 30)],
                   [(13, 12, 12), (12, 12, 11), (11, 10, 10)]+[(10, 10, 9)]*5):
        tree, parts = tree_of_blocks(shapes)
        assert len(tree) == 16**2
        verify(tree, 16, cover_blocks(16, tree, Blocks(parts)))
    rev = allocate(16, [19, 18, 16]+[15]*5, [13, 12, 11]+[10]*5)
    assert len(rev[0]) == len(rev[-1]) == 3
    blocks = find_blocks(8, line, reverse=True)
    assert blocks is not None
    verify(line, 8, cover_blocks(8, line, blocks))
    assert allocate(8, [10, 8, 8, 6], [10, 8, 8, 6]) is None
    print("Assignment and negative partition control passed.")
