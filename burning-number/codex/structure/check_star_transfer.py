"""Check the algebra of notes 35-36 and one explicit cover, with no order sweep."""
from collections import deque
from sympy import symbols, expand

k, m, M, d, h, K, e, c = symbols("k m M d h K e c")
a, b, r, t, u, v, s, p, f = symbols("a b r t u v s p f")
x, y, z, w, A, B, C, D, H, P, L, J = symbols("x y z w A B C D H P L J")
checks = []


def same(name, lhs, rhs):
    diff = expand(lhs-rhs)
    if diff != 0:
        raise AssertionError((name, diff))
    checks.append(name)


# Note 35: root geometry, groups and the residual matching.
same("total order", k+(m-1)*k+2*d*k, (m+2*d)*k)
same("first group threshold", 2*k-H-(k-1-(2*x-(k-H-e)))-1, 2*x+e)
same("later height estimate", 2*k-H-P+(2*v+1+H-P)-1, 2*(k-P+v))
same("later depth estimate", 2*(k-P+(v+1)-1), 2*(k-P+v))
same("cross after advancing", (2*v+1+H-P)-(w-P)-(2*v+1), H-w)
same("zero and fourth", 2*(A+2)-2, 2*(A+1))
same("two triples", 2*(A+2)-1, 2*(A+1)+1)
same("extra edge per triple", r*p+f-(2*p+f), (r-2)*p)
same("two-mark contradiction", 2*(M*(d+1)-M-2*d)+M, 2*d*(M-2)+M)
same("three-mark contradiction", 3*(d+2)-(5+e+2*d), d+1-e)
same("four-mark contradiction", (7+e+3*d)-(7+e+2*d), d)
same("cap spacing", (h+d)-2-(h-2)*(1+x), d-(h-2)*x)
same("strict ratio", 3*h*d-2*d*(h-2), d*(h+4))
same("integer spacing", 2*(h+e)-(2*h+2*d+e), e-2*d)
same("clique count", (h+4)*(2*h-1)-18*h, 2*h**2-11*h-4)
same("positive for h>=6", (2*h**2-11*h-4).subs(h,6+x), 2*x**2+13*x+2)
same("five-pair boundary", 3*(d+2)-(9+2*d), d-3)
same("index gap", 4+2*t+u-(1+t+u), 3+t)
same("outside vertex cover", (2*h+e-5-3*t)-(h-4-2*t)+1, h+e-t)
same("remaining singletons", (2*h+e-5-3*t)-2*(h-4-2*t), e+3+t)
same("rounding by fifths", 5*a-(3*a+b), 2*a-b)
same("last area", (c-t)*(5+t)-5*c, t*(c-t-5))
same("unused label inversion", 2*(K-(K-1-v)), 2*(v+1))

# Note 36: transferring a low radius to the center and spacing all rows.
R = k-1-a
same("shifted residual", 2*k-H-R+D-1, 2*a+1+(R-H)+D)
same("secondary allowance", 2*a+1+z+(2*b-1-z), 2*(a+b))
same("main allowance", 2*a+1+z+(-1-z), 2*a)
same("center left behind", 2*(k-1)-(R+z+1)-(R-z)-1, 2*a-2)
same("center after advance", 2*(k-1)-(R+D)-(R-D)-1, 2*a-1)
same("heterogeneous threshold", 3*(d+1)-(2*(H+d)+e), d-(2*H+e-3))
same("three groups per star", 3*(p-2)-(2*h-p), (3*p+1-2*h)+(p-7))
same("spacing at C=3s", s*h+d-s-(h-2)*s, d+s)
same("uniform threshold", p*(s+d)-2*(s*h+d), d*(p-2)-s*(2*h-p))
same("spaced columns", 6*h*(k/2-s)-2*(h-2)*(k+h), k*h+4*k-6*h*s-2*h*(h-2))
same("ratio comparison", 3*s*(h+4)-18*s-6*(h-2), 3*(s-2)*(h-2))
same("group rounding", 8*p-(9-p)*(3*p+1), 3*p**2-18*p-9)
same("positive for p>=7", (3*p**2-18*p-9).subs(p,7+x), 3*x**2+24*x+12)
same("shift in backup", 2*(H+d-(s+x))-2*(d-x), 2*(H-s))


# A fixed example at k=62. These are literal trees, not estimates of radii.
# Two center paths, 19 wings each, and 11 separate double blocks.
k, h, s, d = 62, 10, 2, 11
K = k//2
C = (k+h-1)//h
adj = []
centers = {}


def vertex(parent=None):
    v = len(adj)
    adj.append([])
    if parent is not None:
        adj[v].append(parent)
        adj[parent].append(v)
    return v


def path(v, length):
    nodes = [v]
    for _ in range(length):
        nodes.append(vertex(nodes[-1]))
    return nodes


def place(radius, v):
    if radius in centers or not 0 <= radius < k:
        raise AssertionError(("bad label", radius))
    centers[radius] = v


for a in (0, 1):
    x = [a] + [K-s+a-((h-1-i)*C)//3 for i in range(1, h)]
    core = path(vertex(0 if a else None), k-1)
    # The second star's first wing has two terminal leaves at depth k-1.
    main = path(core[0], k-a)
    if a:
        vertex(main[-2])
    wings = [main] + [path(core[0], k) for _ in range(2*h-2)]
    place(k-1-a, main[a])
    place(a, core[-1] if a else main[-1])
    for i in (1, 2, 3):
        place(x[i], wings[i][k-x[i]])
    # Three subsequent triples, then six independent wings.
    for t in (0, 1, 2):
        base = 4 + 3*t
        R = k-1-x[1+t]
        place(R, wings[base][k-R])
        for i in (1, 2):
            low = x[3+2*t+i]
            place(low, wings[base+i][k-low])
    for i in range(4, h):
        place(k-1-x[i], wings[i+9][K])

free = [j for j in range(K) if j not in centers]
assert len(free) == d
for j in free:
    block = path(vertex(0), 2*k-1)
    place(j, block[j])
    place(k-1-j, block[k+j])

# Check the actual graph unconditionally by distances from all chosen centers.
assert len(adj) == k*k and sum(map(len, adj)) == 2*(k*k-1)
assert set(centers) == set(range(k))
covered = set()
for radius, start in centers.items():
    depth = {start: 0}
    queue = deque([start])
    while queue:
        v = queue.popleft()
        if depth[v] == radius:
            continue
        for w in adj[v]:
            if w not in depth:
                depth[w] = depth[v]+1
                queue.append(w)
    covered.update(depth)
assert covered == set(range(k*k))
print(f"Notes 35-36: {len(checks)} symbolic checks, {k} radii, {len(covered)} vertices covered.")
