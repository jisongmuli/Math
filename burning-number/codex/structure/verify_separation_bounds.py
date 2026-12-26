"""Integer implications for notes 42-44. Requires z3-solver.

No tree or order enumeration. These checks concern the inequalities only,
not the geometric or graph-theoretic arguments in the notes.
"""
from z3 import And, If, Ints, Not, Or, Solver, sat, unsat

k, H, h, l, B, C, E, z, a, b, c, f, g, t, x, y, i, r, L, S, d, N = Ints(
    "k H h l B C E z a b c f g t x y i r L S d N")
m, J, s = k-1, k-H, l-h
base = [k >= 3, 2*H <= k, k <= 2*H+1]
large = [k >= 63]
checked = []


def test(name, cond, *conclusions):
    solver = Solver()
    solver.add(*base, *cond)
    assert solver.check() == sat, (name, "empty assumptions")
    solver.add(Not(And(*conclusions)))
    res = solver.check()
    if res != unsat:
        raise AssertionError((name, res, solver.model() if res == sat else None))
    checked.append(name)


def ceil2(n):
    return (n+1)/2


# Note 42. h and l count the used high and low radii.
du, dv = 2*l+1-2*b, 2*l+3-2*c
state = [0 <= h, h <= l, l < H]
test("main and first side", state+[g >= 0, g+2*b <= 2*s+1],
     du >= 1, 2*m+g-du <= 2*(m-h))
test("main and second side", state+[g >= 0, g+2*c <= 2*s+3],
     dv >= 1, 2*m+g-dv <= 2*(m-h))
test("two sides", state+[g+2*(b+c) <= 4*s+4], 2*m+g-du-dv <= 2*(m-h))
test("triangular transfer", state+[b >= 0, c >= 0, g >= 0, g+b+c <= 2*s+1],
     g+2*(b+c) <= 4*s+4)
test("larger fee as main", state+[b >= c, g+b+c <= 2*s+1], g+2*c <= 2*s+1)
test("available high slots", state, m-h-(H-l-1) >= H, 2*H >= m)
test("independent set size", state, k-h-l-(H-l)+1 == J-h+1, J-h+1 >= 2)
test("persistence", state, (s+2)*(J-h)-(s+1)*(J-h+1) == J-l-1, J-l-1 >= 0)
test("after first triple", [k >= 6], 2*J > m)
test("after second triple", [k >= 6, 2*f < 3*(k-3)], 3*(J-1) > f)
test("disjoint paths", [k >= 10, 2*f <= m, g >= 3], f-g <= H-4+1)
test("pair displacement", [k >= 10, g >= 0, g/2+b <= 2+x-y],
     g+2*b <= 2*((4+x)-(2+y))+1)

# Note 43. All startup ranges are ranges of groups, not ranges of k.
budget = [E+B-C <= m, E >= 2*C+z, B >= 0, C >= 0, z >= 0]
test("core", budget, E+2*B+z <= 2*m, C+B+z <= m, E+B <= 2*m)
test("capped price", [L >= 2, c >= 0, b >= 0],
     c-b-2*If(c > L, c-L, 0) <= If(c < L, c, L))
test("short components", [L >= 2, t >= 1, t <= 2, c >= 0], 2*(L+c) >= L*t)
test("private paths", large, 2*(m+1)+3*(m-19) > 4*m)
test("first ball and reserve", large, m-4 > 3, m-7 >= m-20,
     m+(m-20) <= 2*(m-10), 2*(m-10) >= m)
test("near startup", large+[1 <= i, i <= 3],
     2*(m+(i+2)*(3*i+3)) < (i+2)*(k-3*i-3))
test("near continuation", large+[4 <= i, i <= 7], 4*m < (i+2)*(k-3*i-3))
test("near slots", large+[1 <= i, i <= 7], 2*i+1 < H, m-i >= H)
test("forest finish", large+[0 <= h, h <= 11], h+5 < H, 6*(J-h+1) > 2*m)
test("far multiplicity", large+[d > m-20, B >= 0, x == m-d+1-B,
     N <= 2*x, N <= x+a, a >= 0, N >= a], k-B-2*N+a >= k-60, k-60 >= 3)
eps = If(B > 0, 1, 0)
interval = large+[B >= 0, z >= 0, S >= z+2*B, t >= 1, t <= m-S]
test("interval reaches a cell", interval, m+t-(t+1+eps) >= z,
     2*t+2*S-eps-(t+1+eps) >= z)
test("far branch", interval+[a >= m+1, E == 2*m-S],
     2*t+2*S-eps+a-2*(m+t+a-E) <= m-1-eps)
test("far payout", interval+[0 <= c, c < m],
     m-1-eps+c+(m-c)-(1-eps) <= 2*(m-1))
test("far startup", large+[1 <= i, i <= 3, 3 <= r, r <= 3*i+4],
     2*(m+(i+2)*(r-3)) < (i+2)*(k-r))
test("far continuation", large, 4*m < 6*(k-16))
test("far final counts", [Or(And(h == 2, l == 3), And(h == 3, l == 4))],
     h+4 <= 7, l+8 <= 12, (l+8)-(h+4) == 5)

# Note 44. a = actual height, y = depth, d = distance to deepest point.
ell = m-c
arm = [0 <= c, 0 <= a, a <= ell, 0 <= y, y <= a, 0 <= d, d <= m]
test("virtual tail", arm+[b >= 0, ceil2(d)-ceil2(ell-y) <= b, r >= 0,
     y > ell-(2*r+1-2*b)], d <= 2*r)
test("minimum fee witness", arm+[b >= 0, ceil2(d)-ceil2(ell-y) > b,
     r == b+ceil2(ell-y)], y > ell-(2*r+1-2*b), d > 2*r)
test("side depth", arm+[x >= 0, d <= a-y+2*x, a+2*x <= m+c],
     ceil2(d)-ceil2(ell-y) <= c)
test("choice of c", [a >= 0, x >= 0, a+x <= m, c == If(a+2*x > m, a+2*x-m, 0)],
     0 <= c, c <= m-a, a+2*x <= m+c)
test("square family", [a > 0, m == 5*a], k+k*(3*a+2*a) == k*k,
     3*a+2*a <= m, 2*(2*m-6*a) > m, 11*a > 2*m)

print(f"Notes 42-44: {len(checked)} unbounded integer checks passed.")
