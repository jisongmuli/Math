"""Unbounded integer implications from notes 49-53 (requires z3-solver).

These checks concern arithmetic. They do not formalize the tree arguments,
the grouping constructions, or the proofs imported from other notes.
"""
from z3 import And, If, Ints, Not, Or, Solver, sat, unsat

k, M, p, n, h, a, b, x, y, t, f, d, r, u, v, w, z, j, i, L, D, q = Ints(
    "k M p n h a b x y t f d r u v w z j i L D q"
)
passed = []


def check(title, assumptions, *conclusions):
    solver = Solver()
    solver.set(timeout=15000)
    solver.add(*assumptions)
    assert solver.check() == sat, (title, "empty or unknown hypotheses")
    solver.add(Not(And(*conclusions)))
    result = solver.check()
    if result != unsat:
        raise AssertionError((title, result, solver.model() if result == sat else None))
    passed.append(title)


# 49. The ceiling for a nonnegative numerator n and denominator m is
# (n+m-1)/m under Z3 integer division.
large = [M == k/128, 2 <= p, 4*p <= M]
S = 4*k-112*M
check("forest scale", large, M >= 8, k >= 128*M, k < 144*M,
      9*S <= 29*k, S > 0, S % 2 == 0)
check("ordinary stages", large, 2*8*M+8*M <= 24*M+1,
      2*10*M+4*M <= 24*M+1, 2*56*M+8*M <= 2*(k-56*M)+1)
check("middle stock", large, k-56*M-12*M-M >= 59*M,
      k-56*M-12*M-M-40*M >= 19*M, 12*M+3*M <= 3*5*M)
check("batch bounds", [M > 0, n >= 19*M, a >= 1, 6*M*(a-1) < n,
      n <= 6*M*a], a >= 4, 4*M*a <= n)
check("spares and bridges", large, 2*(k-56*M)+1 > k,
      53*p <= 14*M, 4*M-M >= p, 2*(26*M-4*M) > 5*p)
check("even residual", large, 31*k-2*S-2*k >= 7*S)
check("transfer scale", large, 2*((S+11)/12) <= 68*M+86,
      56*M-(68*M+86)/2 >= 22*M-43)
check("transfer exclusions", large,
      2*(4*M+5*p+12*(p-1))+2*M < 22*M-43)
check("nearest even representative", large+[0 <= x, x < S/2, a == 2*x,
      b == If(2*a <= S, a, a-S)], b % 2 == 0, 2*b <= S, -2*b <= S)
check("three parts", large+[a >= 0, 4*a <= S],
      2*((a+2)/3) <= 2*((S+11)/12))
check("carry", large+[d >= 7*S, 2*x <= 7*S, x >= 0,
      0 <= i, i <= 3, -S <= 2*y, 2*y <= S],
      d-x >= i*S+y, 2*(i*S-y) <= 7*S)

# 50. Diameter witnesses and the choice of two or three free radii.
check("three-point obstruction", [n <= 3*y+2], 3*(2*y+1) > 2*(n-1))
check("two directions", [D+1 <= n, v == n-1-D, 2*w >= n-D,
      2*u >= n-D], w+u > v)
check("one projection", [h >= 0, w+j >= 2*h, 2*h >= a+b-D],
      w-j <= D-a-b+2*w)
free = [f >= 0, n >= 12*(f+1), n <= 2*k]
check("even order", free+[n % 2 == 0, 0 <= z, z <= f, y == n/2-1-z],
      f < y, y < k, n <= 3*y+2, 2*y+2*z+2 == n)
check("odd order", free+[n % 2 == 1, 0 <= x, x <= f,
      x+1 <= z, z <= f+1, y == (n-3)/2-x-z],
      f+1 < y, y < k, n <= 3*y+2, 2*(x+y+z)+3 == n)
check("one large tree", [n >= 2*k, 0 <= f, f < k, k-1-f <= r, r < k],
      2*r+1 < n)
check("root block", [M >= 1, k >= 25*M, b == k-13*M, 0 <= t, t < 12*M],
      b >= 12*M, b-1 <= k-M, t <= k-M)
check("reserved holes", [h >= 0, 1 <= i, i <= q, h+3*q <= M,
      f == h+3*(i-1)], 12*(f+1) <= 12*M, k-M <= k-1-f)

# 51. Counting admissible widths of a rooted tree.
rooted = [h >= 2, q == h/2, t >= 0, L+t == h, h <= D, D <= 2*h,
          t <= u, 0 <= v, v <= u-t]
check("whole-block radii", rooted, (D+1)/2+q-1 < h+q, D+1 > L)
check("odd widths in interval", [D >= 0, u >= 0],
      (D+2+u)/2-(D+1)/2 >= (u+1)/2)
check("prefix rounding", [a >= 0, u >= 0],
      (a+1)/2+(If(u>a, u-a, 0)+1)/2 <= (a+u+1)/2)
check("height and branches", rooted, (u+1)/2-(v+1)/2 >= t/2,
      t/2+(L+1)/2 >= q)
check("ball at the end", [r >= 0, 0 <= i, 0 <= b, b <= i,
      i+b <= 2*r], If(i >= r, i-r, r-i)+b <= r)
check("depth in prefix", [0 <= a, a <= h, 1 <= j, j <= h,
      a > h-j+1], 1 <= h+1-a, h+1-a <= j)
check("free choice", [q > j, j >= 0, r >= q-j-1],
      2*r+1 >= 2*(q-j)-1)

# 52. A truncation sum, one-step deletion, and the diameter corollary.
check("rounding", [k >= 1, h == k/22, q == h/2], k/44 == q,
      k >= 22*h, Or(h == 0, h+q < 5*h))
check("even surplus step", [j >= 1, t == 2*j],
      t*t == 4*j*j, j*j-(j-1)*(j-1) == t-1)
check("odd surplus step", [j >= 1, t == 2*j+1],
      t*t == 4*j*(j+1)+1, j*(j+1)-(j-1)*j == t-1)
check("level shift", [0 <= d, d <= h, z >= 1, a == If(d+1>z, d+1-z, 0)],
      a <= d, h+1-a >= h+1-d)
check("deletion sum", [j >= 0, q > j],
      (j+1)*(2*q-j-1)-j*(2*q-j) == 2*(q-j)-1)
check("remaining table", [k >= 2, q == k/44, 0 <= j, j <= q], k-j >= 2)
check("diameter gain", [k >= 2, q == k/44, j == If(q > 0, q-1, 0)],
      2*(k-j)-4+j*(2*q-j) == 2*k-4+j*j)
check("surviving distance from a cut", [r >= 0, u >= 1, b <= u,
      u+b >= 2*r+1, r >= q-j-1], u >= r+1, u >= q-j)
check("cluster obstruction", [p >= 1, D >= 0, p+D <= q, t == D+1],
      1 <= t, t <= q, q-t+2 > p)
check("punctured forest", [M >= 1, 1 <= h, h <= M, k >= 128*M,
      0 <= f, f <= h/2, q == h/2-f, j >= 0, j <= q],
      f+j <= M, h+h/2 <= k, h/2-f-j == q-j)

# 53. Budget after splitting a connected subtree into rooted paths.
core = [M == k/128, p >= 1, q >= 0, q+105*p <= M,
        a == 12*(q+3*p), h == M-a+1, h >= 1, 2*q <= h]
check("few leaves", core, 4*p <= M, 47*M <= k, h+h/2 < k)
check("short block cap", core+[n < 31*k], n < 35*(k-13*M))
check("ordered short blocks", core+[1 <= i, i <= p, 0 <= f, f <= q],
      a >= 12*(f+3*(i-1)+1))
check("total after short blocks", core+[0 <= i, i <= 35*p, 0 <= f, f <= q],
      f+3*i <= M)
check("no exceptions", [p >= 1, k >= 13440*p, M == k/128],
      105*p <= M, M-36*p+1 >= 1)

print("Notes 49-53:", len(passed), "integer implications verified.")
