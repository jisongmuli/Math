"""Verify symbolic steps and named constructions from notes 33-34.

No order sweep. Recompute cover distances without calling the constructor's
traversal or allocation functions.
"""
from sympy import expand, symbols
from paired_blocks import burn_tree, cover_blocks, partition

k, K, R, l, y, s, A, B, J = symbols("k K R l y s A B J")
a, b, c, x, z, h, m, d, G, p, t = symbols("a b c x z h m d G p t")
checked = []


def same(name, lhs, rhs):
    diff = expand(lhs - rhs)
    if diff != 0:
        raise AssertionError((name, diff))
    checked.append(name)


same("balanced volume", b*(2*k+2)+b*(2*k-2)+c*2*k, 2*k*(2*b+c))
same("projected rays", 2*(A+B+J), (A+B+2*J)+(A+B))
same("two orientations", (4*R+2)+(4*l+2), 2*(2*R+2*l+2))
same("third terminal bound", (2*R+2*l+1)-(2*R+1), 2*l)
same("X branch excess", (2*l+2)+(2*R+1)-(2*R+2*l+1), 2)
same("Z branch excess", A+B+(2*R-B)+(2*l-A)+2-(2*R+2*l+1), 1)
same("supplement requirement", 2*l-(k-1-s), s+1-(k-2*K)-2*(K-l))
same("long capacity", 2*(k-1-p)+2*(p+1)+1, 2*k+1)
same("short capacity", 2*(k-2-p)+2*p+1, 2*k-3)
same("ordinary capacity", 2*(k-1-p)+2*p+1, 2*k-1)
same("long gap", 2*(K-z-1)-(p-x-1), 2*(K-z)-1-(p-x))
same("short gap", 2*(K-z)-(p+1-x), 2*(K-z)-1-(p-x))
same("long sentinel", 2*(K-z-1)-(p+1), 2*(K-z)-1-(p+2))
same("short sentinel", 2*(K-z)-(p+2), 2*(K-z)-1-(p+2)+1)
same("sparse ordinary slots", 2*(2*d)-1-3*d, d-1)
same("two offsets", 2*(G-1)-1-G, G-3)
same("ceiling slack", 2*(d+2*m)-(d+2*(m+1)), (d-2)+2*m)
same("critical shift", (t-1)+2*m, (t+2*m)-1)
same("template gap", 2*(a*d-z)-((a*t+x)-(a*(t-d)+z)), a*d-x-z)
same("template sentinel", 2*(a*d-z)-(a*(d-1)+x+1), a*(d+1)-x-2*z-1)
same("reversal first size", 2*(2*K)+2*(K-1), 3*(2*K)-2)
same("net flow", x-(A-B), x+B-A)
same("lower infeasibility", (x-2*m-(A-h))-h, x-2*m-A)
same("upper infeasibility", (x+2*m+(B-h))+h, x+2*m+B)
same("too few blocks", (2*K)**2-(K-1)*(4*K+2), 2*K+2)
same("too many blocks", (K+1)*(4*K-2)-(2*K)**2, 2*K-2)
same("square family order", (4*k+2)+(4*k-2)+(K-4)*2*k, 2*k*K)
same("separated markers", 3+2+(K-4), K+1)
same("closest cross distance", k+(2*k-2)-2*k, k-2)


def attach(adj, v, count):
    for _ in range(count):
        w = len(adj)
        adj[v].append(w)
        adj.append([v])
        v = w


def verify(adj, k, centers):
    if len(adj) != k*k or centers is None:
        raise AssertionError("No certificate")
    covered = set()
    for radius, center in centers.items():
        assert 0 <= radius < k and 0 <= center < len(adj)
        ball = {center}
        for _ in range(radius):
            ball |= {v for u in ball for v in adj[u]}
        covered |= ball
    assert covered == set(range(len(adj)))


# Section 4 of note 34, with two extra paths at the shared junction.
k = 12
tree = [[]]
attach(tree, 0, 4*k+1)
attach(tree, k, 4*k-2)
attach(tree, k, 2*k)
attach(tree, k, 2*k)
verify(tree, k, burn_tree(k, tree))

# Sections 3.2-3.3 of note 33. The ordinary slots start at 0,3,4,5;
# s=2 forces the switch and the last tripod needs three balls.
tree = [[]]
attach(tree, 0, 47)
pieces = [range(26), range(26, 48)]
for _ in range(4):
    z = len(tree)
    attach(tree, 0, 1)
    for length in (10, 7, 6):
        attach(tree, z, length)
    pieces.append(range(z, z+24))
answer = cover_blocks(k, tree, pieces)
verify(tree, k, answer)
assert answer[2] in pieces[-1] and answer[9] in pieces[2]
verify(tree, k, burn_tree(k, tree))

# Section 5 of note 33. This construction must not accept the three sizes.
star = [[]]
for _ in range(k-1):
    attach(star, 0, k+1)
assert len(star) == k*k and partition(k, star) is None
# Odd k. One k-point central block, one pair and one ordinary block.
k = 7
odd = [[]]
attach(odd, 0, k-1)
attach(odd, 0, 2*k+2)
attach(odd, 0, 2*k-2)
attach(odd, 0, 2*k)
odd_solution = burn_tree(k, odd)
verify(odd, k, odd_solution)
assert k//2 in odd_solution
# Change the root so the middle block has to be closed lower in the tree.
labels = list(range(k*k))
labels[0], labels[k] = k, 0
rev = [[labels[y] for y in odd[v]] for v in labels]
assert any(0 in b and len(b) == k for b in partition(k, odd))
assert any(0 not in b and len(b) == k for b in partition(k, rev))
verify(rev, k, burn_tree(k, rev))
print(f"Notes 33-34: {len(checked)} identities, five covers and one obstruction OK.")
