"""Fixed examples and direct ball checks for notes 42 and 44."""
from collections import deque
from virtual_arms import burn_virtual


def path(adj, w, length):
    result = []
    for _ in range(length):
        v = len(adj)
        adj[w].append(v)
        adj.append([w])
        result.append(v)
        w = v
    return result


def cover(adj, pieces, core_size, title):
    balls = burn_virtual(adj, range(core_size), pieces)
    assert balls is not None
    marked = set()
    for r, v in balls.items():
        assert 0 <= r < len(pieces)
        seen, queue = {v}, deque([(v, 0)])
        while queue:
            x, dist = queue.popleft()
            if dist == r:
                continue
            for y in adj[x]:
                if y not in seen:
                    queue.append((y, dist+1))
                    seen.add(y)
        marked.update(seen)
    assert marked == set(range(len(adj)))
    print(title, len(adj), "vertices,", len(balls), "nonempty balls")


# Full square with a side leaf and repeated roots, note 42.
adj = [[]]
path(adj, 0, 10)
parts = [(min(i, 10), path(adj, min(i, 10), 11)) for i in range(12)]
parts[0][1].extend(path(adj, parts[0][1][0], 1))
assert len(adj) == 144
cover(adj, parts, 11, "Separated tips")

# Only two mutually distant tips can coexist, note 44, section 3.
a = 4
k = 5*a+1
adj = [[]]
path(adj, 0, k-1)
parts = []
for w in range(k):
    p = path(adj, w, 3*a)
    parts.append((w, p + path(adj, p[a-1], a) + path(adj, p[a-1], a)))
assert len(adj) == k*k
cover(adj, parts, k, "Virtual tips")

# Zero budget. A nonzero c at the first root is necessary.
adj = [[]]
path(adj, 0, 10)
p = path(adj, 0, 8)
parts = [(0, p + path(adj, p[3], 2))]
parts.extend((2, path(adj, 2, 10)) for _ in range(10))
cover(adj, parts, 11, "Positive root allowance")
# Another piece at that same root prohibits the positive c.
empty = [[]]
path(empty, 0, 10)
p = path(empty, 0, 8)
blocked = [(0, p + path(empty, p[3], 2))] + [(0, [])]*10
assert burn_virtual(empty, range(11), blocked) is None

# Three labels, including a singleton, and a nominal tail that can be empty.
adj = [[1, 2], [0], [0]]
cover(adj, [(0, [1]), (0, [2]), (0, [])], 1, "Short pieces")
print("All fixed geometry checks passed.")
