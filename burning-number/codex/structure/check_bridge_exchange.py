"""Symbolic checks and two fixed distance certificates for notes 38 and 39."""
from collections import deque

from sympy import expand, symbols

checks = []


def same(label, lhs, rhs):
    residual = expand(lhs-rhs)
    if residual != 0:
        raise AssertionError((label, residual))
    checks.append(label)


B, L, g, c, X, dlt, E, F, S = symbols("B L g c X delta E F S")
r, h, h1, h2, e, J, p, q, t, a, d, Z, eps, k, K = symbols(
    "r h h1 h2 e J p q t a d Z eps k K")
A, N, H = B+g+c, B+L+g, c+X+dlt
same("root edge cost", N-1-(A-H), L+X+dlt-1)
same("axis projection", N-1-E-B+h, L+g-1-E+h)
same("two perpendiculars", L+g-1-E+h2-(g+X-h1)+h1+h2-2*e,
     L-1-E-X+2*(h1+h2-e))
same("unspent edges", 2*E-(E+X+1), E-X-1)
same("branch cap", L+X+dlt-1-X-1, L+dlt-2)
same("true pair projection", A-(L+X+dlt-1)-L-g,
     B-(2*L+X+dlt-1)+c)
same("true pair side height", N-1-(S+h1+h2)-L+2*h2-r+h1-A,
     h2-r-S-c-1)
same("gap contradiction", L+X+dlt-1-c-1-S-g-X,
     L+dlt-2-S-(g+c))
same("virtual far point", A-H, B+g-X-dlt)
same("virtual split", 2*(A-H)-(N-1), B+g-L-2*X-2*dlt+1)
same("extra branch", 2*(A-H)-(N-1)+X+1-(g+L),
     B-(2*L+X+dlt-1)+1-dlt)
same("virtual side height", L+A-H-(N-1-E), E-X-dlt+1)
u, v, x, w, i, j, h0 = symbols("u v x w i j h0")
same("two rooted choices", 2*k-v+u+(v-u-c), 2*k-c)
same("combined middle", (2*k-c)+(v+c-u), (2*k-u)+v)
same("long path slack", (2*k-u)+v-(2*k+c), v-u-c)
same("long side gap", 2*k+c-(2*k-v)-v, c)
same("standard index sum", (2*i+1)+(2*(K-1-i)+1), 2*K)
same("translated index sum", (2*i+1)+(2*(K-i)+1), 2*K+2)
same("translated reach", 2*k-u-1-x-(v-u-1+X), 2*k-v-x-X)
same("translated first bound", 2*u+(u-1)-1, 3*u-2)
same("translated second bound", u+2*(u-1)-1, 3*u-3)
same("middle block label condition", 2*(K-(a+K-2*a-h)), 2*(a+h))
same("independent path assignment", 1+2*(K-1)+1+2*(k-K)+1, 2*k+1)
same("independent translation", 3+2*(K-1)+1+2*(k-K)+1, 2*k+3)
same("paired long path", 2*(k-1-t)+1+2*(t+1)+1, 2*k+2)
same("effective table", 2*(k-eps-1-t)+1+2*t+1, 2*(k-eps))
same("fork equality", 2*(k-eps-1-t)+1+(2*t+1), 2*(k-eps))
same("fork spacing", 2*(k-eps)-2*h-2*(2*t+1-h), 2*(k-eps)-2*(2*t+1))
same("third residual", 2*(k-eps)-d-2*(k-eps-1-t), 2*t+2-d)
same("first high index", 2*(k-eps)-2*(k-K+a)-1, 2*K-2*a-1-2*eps)
same("first high margin", k-1-a-eps-(2*K-2*a-1-2*eps), k-2*K+a+eps)
same("borrowable interval", k-1-d-(2*t+1-d), k-2-2*t)
same("interval length", k-2-2*(K-1-a-Z-eps), k-2*K+2*(a+Z+eps))
same("cropped interval", 2*(a+Z+eps)+1-a-eps, a+2*Z+eps+1)
same("no left loss", 2*(a+Z+eps)+1-eps-2, 2*Z+2*a+eps-1)
same("no split on left", a+2*Z+eps+1-1, 2*Z+a+eps)
print(f"Notes 38-39: {len(checks)} symbolic identities passed.")


class Certificate:
    def __init__(self, k):
        self.k = k
        self.graph = []
        self.balls = {}

    def edge(self, x, y):
        self.graph[x].append(y)
        self.graph[y].append(x)

    def path(self, n, attach=None):
        vertices = list(range(len(self.graph), len(self.graph)+n))
        self.graph.extend([] for _ in vertices)
        for x, y in zip(vertices, vertices[1:]):
            self.edge(x, y)
        if attach is not None:
            self.edge(attach, vertices[0])
        return vertices

    def put(self, radius, center):
        assert radius not in self.balls
        self.balls[radius] = center

    def exact_path(self, vertices, *radii):
        offset = 0
        for radius in radii:
            self.put(radius, vertices[offset+radius])
            offset += 2*radius+1
        assert offset == len(vertices)

    def bridge(self, i):
        k = self.k
        j = k//2-1-i
        u, v = 2*i+1, 2*j+1
        left, right = self.path(2*k+1), self.path(2*k-1)
        self.edge(left[u], right[0])
        self.exact_path(left[:u], i)
        self.exact_path(left[v+1:], k-1-j)
        self.exact_path(left[u:v+1][::-1]+right, j, k-1-i)
        return left[0]

    def verify(self):
        n = len(self.graph)
        assert n == self.k**2 and sum(map(len, self.graph)) == 2*n-2
        assert sorted(self.balls) == list(range(self.k))
        covered = set()
        for radius, center in self.balls.items():
            distance = {center: 0}
            queue = deque([center])
            while queue:
                x = queue.popleft()
                for y in self.graph[x]:
                    if y not in distance:
                        distance[y] = distance[x]+1
                        queue.append(y)
            assert len(distance) == n
            covered.update(x for x in distance if distance[x] <= radius)
        assert len(covered) == n
        print(f"All {n} vertices covered by {self.k} distinct radii.")


def rooted_exchange():
    cover = Certificate(32)
    # Indices 0 and 15. The largest radius takes an entire short tree.
    long = cover.path(65)
    short = cover.path(63, long[0])
    cover.put(31, short[31])
    cover.exact_path(long, 0, 15, 16)

    # Indices 1 and 14. Radius 30 crosses into the short tree.
    road = cover.path(65, long[0])
    short = cover.path(62, road[0])
    cover.path(1, short[42])
    cover.put(30, road[5])
    cover.put(14, road[50])
    cover.put(17, short[42])
    cover.put(1, short[60])

    # Indices 2 and 13. Here c=3. The short tree sends radius 29 back.
    road = cover.path(67, long[0])
    root = cover.path(1, road[3])[0]
    first = cover.path(30, root)
    cover.path(29, root)
    cover.path(1, root)
    cover.put(29, root)
    cover.put(2, first[27])
    cover.exact_path(road[3:], 18, 13)
    # All remaining groups use the middle gap.
    for index in (3, 4, 5, 6, 7):
        cover.edge(long[0], cover.bridge(index))
    cover.verify()


def change_parity():
    cover = Certificate(12)
    spine1, spine2 = cover.path(21), cover.path(21)
    for tree in (spine1, spine2):
        cover.path(1, tree[2])
        cover.path(1, tree[18])
    road1, road2 = cover.path(25), cover.path(25)
    # The two forked trees have the same forbidden position t=1.
    # First take one out. Its designated road need not be adjacent.
    cover.put(11, spine1[10])
    cover.exact_path(road1, 0, 5, 6)
    link = cover.bridge(1)
    # The other row now starts at t=2.
    cover.put(2, spine2[2])
    cover.put(8, spine2[12])
    cover.put(9, road2[9])
    cover.put(3, road2[21])
    cover.edge(spine1[10], spine2[10])
    cover.edge(spine2[10], link)
    cover.edge(link, road1[12])
    cover.edge(road1[12], road2[12])
    cover.verify()


if __name__ == "__main__":
    rooted_exchange()
    change_parity()
