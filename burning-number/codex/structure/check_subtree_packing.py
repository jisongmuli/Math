"""Fixed packing, transversal and burning certificates for note 62."""
from check_forest_payment import tree_of_blocks, verify
from subtree_packing import packing, even_packing, cover_packing, cover_even


def components(tree, vertices):
    left = set(vertices)
    while left:
        queue = [left.pop()]
        for v in queue:
            for w in tree[v]:
                if w in left:
                    queue.append(w)
                    left.remove(w)
        yield set(queue)


def check(tree, k, d, success):
    # For d=0 a five-leaf test suffices. For d=2, compute f independently
    # by growing a longest path twice toward a farthest remaining point.
    def qualifies(vertices):
        if len(vertices) < 2*k-2+d:
            return False
        def farthest(starts):
            order = list(starts)
            back = {v: None for v in order}
            for v in order:
                for w in tree[v]:
                    if w in vertices and w not in back:
                        back[w] = v
                        order.append(w)
            return order[-1], back
        x, _ = farthest([next(iter(vertices))])
        hull = {x}
        for _ in range(3):
            x, back = farthest(hull)
            while x is not None:
                hull.add(x)
                x = back[x]
        return len(vertices)-len(hull) >= d+1
    result = packing(tree, k, d)
    assert len(result.hits) == len(result.blocks)
    assert (len(result.hits) >= k//2) == success
    used = set()
    for v, block in zip(result.hits, result.blocks):
        assert not used.intersection(block) and v in block
        assert len(list(components(tree, block))) == 1 and qualifies(set(block))
        used.update(block)
    rest = set(range(len(tree)))-set(result.hits)
    assert all(not qualifies(c) for c in components(tree, rest))
    print("Matching packing and hitting set of size", len(result.hits))


if __name__ == "__main__":
    a, _ = tree_of_blocks([(4, 4, 3, 2, 2)]*4)
    assert len(a) == 8**2
    check(a, 8, 0, True)
    verify(a, 8, cover_packing(8, a))
    # Extra nine points cannot compromise the odd-round count.
    b, _ = tree_of_blocks([(3, 3, 3, 2, 2, 2, 2)]*4+[(8,)])
    assert len(b) == 9**2
    check(b, 9, 2, True)
    balls = cover_packing(9, b)
    assert 4 not in balls
    verify(b, 9, balls)
    line, _ = tree_of_blocks([(63,)])
    check(line, 8, 0, False)
    assert cover_packing(8, line) is None
    verify(line, 8, cover_even(8, line))
    small, _ = tree_of_blocks([(3,)])
    verify(small, 2, cover_even(2, small))
    mixed, _ = tree_of_blocks([(7, 4, 3, 2, 2), (20,), (23,)])
    check(mixed, 8, 0, False)
    star, _ = tree_of_blocks([(1,)*63])
    result = even_packing(8, star)
    assert len(result.hits) == 1 and len(result.hits[0]) == 64
    assert cover_even(8, star) is None
    print("Fixed packing and parity contraction checks passed.")
