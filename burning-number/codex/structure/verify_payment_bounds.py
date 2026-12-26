"""Arithmetic in notes 54-62. Requires z3-solver; no finite order sweep.

This does not formally verify the geometric, matching, or DP arguments.
"""
from z3 import And, If, Ints, Not, Or, Solver, sat, unsat

a, b, c, d, e, f, g, h, i, j, l, m, n, o, p, q, r, s, t, u, v, w, x, y, z = Ints(
    "a b c d e f g h i j l m n o p q r s t u v w x y z")
N, L, G, H, B, D, R, K, k, M = Ints("N L G H B D R K k M")
done = []


def check(label, conditions, *claims):
    solver = Solver()
    solver.set(timeout=8000)
    solver.add(*conditions)
    assert solver.check() == sat, (label, "empty or unknown hypotheses")
    solver.add(Not(And(*claims)))
    result = solver.check()
    if result != unsat:
        raise AssertionError((label, result, solver.model() if result == sat else None))
    done.append(label)


# 54
windows = [G >= L, g == G/2, w == G-L]
check("reflected window", windows+[g < b, b < L], 1 <= L-b, G-b <= g)
check("union increment", [x >= 1, w >= 0],
      If(x <= w+1, x, w+1) == 1+If(w < x-1, w, x-1))
check("deficiency formula", windows+[j >= 1, H >= j, H <= N,
      r == N-H-g+w+j+e+o], H-j+r == N+(G+1)/2-L+e+o)
check("two ball endpoint", [D <= 2*(b+r)+1, D > 2*b, 0 <= i,
      i-h < D-2*b, 2*x <= e, D+e <= 2*(b+r)+1], i+2*x-h+1 <= 2*r+1)
check("combined price", [m == N+1, t > 0, 2*t <= N],
      m*(m+1)-(m-2*t)*(m-2*t+1) == 2*t*(2*N+3-2*t),
      t*(2*N+1)-t*(2*N+3-2*t) == 2*t*(t-1))

# 55
tied = [2 <= t, 2*t <= N, g == L-N+t-1, w == 2*g-L,
        w >= t, g >= 1]
check("even", tied+[n == 2*L+2], n-2*N-3+2*t == 2*g+1, N+g+1-L == t)
check("odd", tied+[n == 2*L+1], n-2*N-3+2*t == 2*g, N+g-L == t-1,
      2*g-1 >= L)
check("two free low entries", tied+[b >= g+2], 2*g-b <= g-2, g+(g-1) >= L)
check("shifted upper positions", tied+[0 <= i, i < t, j >= t, x >= i, x <= j+w,
      y == If(i+1 > x-w, i+1, x-w), a == x-i],
      1 <= y, y <= j, 2*g+y-x >= L, y-x == If(1-a > -w, 1-a, -w))
check("increasing maximum", [x < y, i >= 0, w >= 0],
      If(i+1 > x-w, i+1, x-w) < If(i+2 > y-w, i+2, y-w))
check("big saving", tied+[a >= t], If(1-a > -w, 1-a, -w) <= 1-t)
check("obstruction sum", tied,
      2*t*(L-N)+t*(2*t-1) == t*(2*(L-N+t-1)+1))
check("gap among lower outliers", tied+[d >= 1, d <= t], 2*g-d >= L)
check("higher outlier pays", tied+[c >= 1, c < t], w >= t-c)
check("sharp example", [t >= 2, N == 6*t, L == 11*t+2, s == 7*t+1,
      g == L-N+t-1], g == 6*t+1, 2*g-L == t, s-g == t, L-s-1 == 4*t,
      s < 9*t, 2*L < 4*g+2)

check("outer pair pays all others", tied+[s >= g+t, L >= s+2, r == L-s-1,
      i >= 0, i < t-1, a >= 0, a < t],
      r >= 1, g+i+1 < s, 2*g+1-a >= L, (2*g-(s+r)) >= t-1)
check("two equal side heights", [L == r+s+1, D == 2*L-2*h,
      1 <= h, h <= r, r < s, i == 2*r+1-h],
      D-2*i == 2*(s-r), D > 2*s, D-i+h == 2*s+1, i+h == 2*r+1)
check("symmetric side obstruction", [L == r+s+1, 1 <= h, h <= r, r < s],
      2*(s-r)+2*h+2*(2*r+1-h) == 2*L)

# 56
fork = [b >= 1, R == 2*N-b, t == 7*b+2, 2*t <= N, g == N+t-b-1,
        G == 2*g, L == 2*N, w == G-L]
check("side branches", fork+[a <= 2*b-1], 4*(N+b)+2-a > 4*N)
check("pile cost", fork, G+2*N+3-2*t == 2*R+1, w == 12*b+2,
      N+g-L == t-b-1, g-5*b-1 == N+b)
check("sparse upper band", fork+[j < t], g-N+j <= 13*b+2)
check("sum of defects", fork+[c >= 0, e >= 0, o >= 0, e+o <= b],
      e < w, N+g-L+e+o-c <= t-1-c)
check("second stock", fork+[0 <= c, c <= t-1, 0 <= x, x <= c, a >= x+3*b+2],
      w+1 >= x+3*b+2, g-3*b-1 >= N+b, a-b >= x+2*b+2)
check("retargeted mate", fork+[h > g, r >= g-w, r < y, h+y <= G],
      h+r >= L, h+r <= G)
check("remaining gap", fork+[0 <= x, 1 <= a, a <= x+3*b+1,
      g+a <= s, s < R, u == s-N], g-a >= N+3*b-x, 0 < u, u < N,
      L-s == N-u, (t-1-c+x)+(c-x) == 7*b+1)
check("Dot parameters", fork+[m == N+1, x == R-s],
      2*m-R == b+2, R+N-x == N+s, 2*R+2*(b+2)-4 == 4*N)
check("one-branch contraction", [m == N+1, N <= s, s < R,
      s+m <= n, n < 2*R-s+m], 0 < 2*R-s+m-n, 2*R-s+m-n <= 2*(R-s),
      2*R-s+m <= 2*R+1)

# 57 and 58
check("local donation", [K == k/2, s == k-1-y, l < K],
      2*l-y <= s+1-2*(K-l), 2*l+1-y <= s+2-2*(K-l))
check("row shift", [s == k-1-y, u == s+1-d],
      (u > l) == (k-1-l-d >= y))
bound = u+d-2*(v+1)*(d+1)
check("one released label", [v >= 0, d >= 0, u <= l+(v+1)*(d+1)],
      bound <= l-v*d-v-1)
check("prefix", [v >= x, x >= 0, d >= 0, u <= t+x*(d+1)],
      bound+1 <= t-1-2*(v-x)-x-(2*v+1-x)*d, bound <= t-2-2*(v-x))
check("strong prefix", [v >= x, x >= 0, d >= 0, Or(x > 0, d > 0)],
      x+(2*v+1-x)*d >= 1)
check("extra gap", [v >= 0, u <= t, K-l >= v+2], u+1-2*(K-l) <= t-2-2*v)
check("long and ordinary", [s < t, l <= K-1-w], s+2-2*(K-l) <= t-1-2*w)
check("disjoint parity", [v >= x, w >= 0], t-2-2*(v-x) != t-1-2*w)
check("two-way equality", [D+2*x >= 2*(R+l+1), D+2*y >= 2*(R+l+1),
      D+x+y <= M, M <= 2*c, c <= R+l+1],
      x == y, D+2*x == 2*c, D % 2 == 0, M == 2*c)
check("three far points", [R > l, c <= R+l+1, a >= b, b >= h,
      b+h >= 2*R+1, a+b+h <= 2*c], a <= 2*l+1, R+1 <= b, 2*R >= b)
check("supplementary ball", [a >= y, c <= R+l+1, j+a+b <= 2*c,
      f == 2*R-b, q == 2*l+1-y], j-f <= q+1)

# 59 and 60
check("four-point price", [2*b+D == M, D+b == j], 2*j == D+M)
check("dummy entries", [p >= m, m >= 0], (x+p-m <= p*B) == (x-m <= p*(B-1)))
bands = [p >= 1, a >= 0, k >= 2*(p+a), 0 <= j, j < p, 0 <= l, l < p,
         R == k-1-j, r == a+l, B == k+a]
check("distinct bands", bands, R > r, R >= k-p, R+r+1 == B+l-j)
check("shifted subsidy", bands+[s == k-1-y], 2*r+1-y <= s+2-2*(p-l))
check("total width", [p >= 1, a >= 0, k >= 2*(p+a)],
      (a+p)*(a+p)-a*a+k*k-(k-p)*(k-p) == 2*p*(k+a))
# 61
check("reverse cost", [d > 0, j >= 0, j < d],
      B+(h+d)-h == B+d, B+(h+j)-(h+j+1) == B-1)
check("reverse donors", [x > v, v >= 0, d >= 1, c >= 0,
      s+1 <= h+v*(d+1), p-l >= 1+c+v*(d+1)],
      s+2-2*(p-l) <= h-1-2*c-v*(d+1))
check("reverse prefix", [v >= x, x >= 0, d >= 1, c >= 0,
      s+1 <= t+x*(d+1), p-l >= 1+c+v*(d+1)],
      s+2-2*(p-l) <= t-1-2*c-2*(v-x))
check("short donors", [u > w, w >= 0, s <= b+2*(w+1), c >= 0,
      p-l >= c+2+w], s+2-2*(p-l) <= b)
check("short prefix", [w >= u, u >= 0, s <= t+2*u, c >= 0, p-l >= c+2+w],
      s+2-2*(p-l) <= t-2-2*c-2*(w-u))
check("three streams", [0 <= i, i < c, w >= u, v >= x],
      t-1-2*i > t-1-2*c-2*(v-x), t-1-2*i > t-2-2*c-2*(w-u),
      t-1-2*c-2*(v-x) != t-2-2*c-2*(w-u))
check("reverse cap", [If(c-k+1 >= 0, c-k+1, 0) <= p, p >= 1],
      c <= k+p-1)
# 62
check("seed payment", [M >= 0, M <= n-2-s, n >= 2*B-2+s, c == 1+M/2],
      2*If(c-B+1 > 0, c-B+1, 0) <= n-2*B+2-s)
check("integer total", [2*x <= n-2*p*B+2*p-s, s >= n-2*p*B-1], x <= p)
check("odd seeds", [k == 2*K+1, K >= 1, n <= k*k], n-2*k*K-1 <= 2*K)
check("even seeds", [k == 2*K, K >= 1, n <= k*k], n-2*k*K-1 <= -1)
check("contraction count", [k == 2*K, K >= 2], (k-1)*(K+1) > k*K)
print("Notes 54-62:", len(done), "integer implications verified.")
