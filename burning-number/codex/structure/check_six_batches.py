"""Symbolic checks for note 37, independent of the number of rounds.

Inequalities are certified by expanding in nonnegative slack variables.
The script does not check the geometric arguments or enumerate trees.
"""
from sympy import Poly, Rational as F, expand, sympify, symbols

checked = []


def identity(name, lhs, rhs):
    diff = expand(lhs - rhs)
    if diff != 0:
        raise AssertionError((name, diff))
    checked.append(name)


def nonnegative(name, diff):
    expr = expand(sympify(diff))
    coeffs = Poly(expr).coeffs() if expr.free_symbols else [expr]
    if any(c < 0 for c in coeffs):
        raise AssertionError((name, expr))
    checked.append(name)


m, d, r, w, v, u, h, b, g, j, z = symbols("m d r w v u h b g j z")
M = 49 + m
V = 1 + v
q = V + w
s = 9*q + r
# Only s >= 9q is used below, so r need not be bounded by 8.
Xnum = lambda n: expand(3*(n+2*d-1)-3*M*s-M*d)
identity("first bound on M*X", Xnum((M+1)*s+(M/3-2)*d), 3*(s-1))
identity("second bound on M*X", Xnum(55*M*s/54+(M/3-2)*d), M*s/18-3)
nonnegative("threshold V=1", 1+F(49, 6)-9)
nonnegative("integer margin V>=2", 1+49*(V+1-1)/3-(9*(V+1)-1)-F(1, 3))
nonnegative("center bound A", 50*M/49-(M+1))
nonnegative("center bound B", 50*M/49-55*M/54)
nonnegative("endpoint windows", 6*(s-3*q)-(4*s-3))
nonnegative("open walk s coefficient", 2*(M-21)-(50*M/49+6))
nonnegative("open walk d coefficient", 2*(M-21)/3-(M/3+1))
nonnegative("open walk V coefficient", (M-21)/3-1)
for t in (1, 2, 3):
    nonnegative(f"open shift {t}", 2*d+2*V-1-t*(2*d+V)/3)
    nonnegative(f"closed shift {t}", d-t*d/3)

k, e, theta, a, y, t = symbols("k e theta a y t")
P = k-1-a
identity("core and good root", k+(k-1)-2*s+1, 2*(k-s))
identity("single low residual", e+a+(2*b-(e-a-theta)), 2*(a+b)+theta)
identity("required depth", k+e-(k-1-2*j+e), 2*j+1)
identity("two low widths", 2*j+1+2*h+1, 2*(j+h)+2)
identity("cross distance", 2*(j-a)-1+y-z, y-1+2*j-z-2*a)
identity("prefix diameters", 2*(k-1)-2*a, 2*P)
nonnegative("largest J", 50*s+2*d-1-2*(4*s+d+V-1))

# Each batch consists of V consecutive rows and changes one column.
starts = [3*q, 6*q, q, 7*q, 2*q, s-V]
cols = [1, 1, 2, 2, 3, 3]
cuts = [3*q+V, 3*q, s-5*q, 6*q, s-5*q, s-V-2*q]
order = [2, 4, 0, 1, 3, 5]  # ascending by row, zero-based
previous_end = 0
for i in order:
    nonnegative(f"disjoint rows {i+1}", starts[i]-previous_end)
    previous_end = starts[i]+V
identity("end of last row block", previous_end, s)

target = s
for i, (start, col, cut) in enumerate(zip(starts, cols, cuts), 1):
    demand = col*s+start+V
    identity(f"transfer {i}", demand-cut, target)
    target = demand
    gap = col*s+V-cut  # omitting the additional nonnegative d
    nonnegative(f"cluster distance {i}", gap-(s-3*q))
    nonnegative(f"covers last row {i}", gap-(start+V-1))
    nonnegative(f"positive cut {i}", cut-1)
identity("unused interval starts at 4s", target, 4*s)
for rank, i in enumerate([1, 0, 2, 4, 3, 5]):
    nonnegative(f"case II supplemental {i+1}", s-(6-rank)*V-cuts[i])
nonnegative("case III first class count", (s-6*V)-3*V)
nonnegative("case III places", s-3*V-6*V)
for i in (0, 2, 4):
    nonnegative(f"case III rows {i+1}", s-3*V-starts[i]-V)
for i in (1, 3, 5):
    nonnegative(f"case III supplemental {i+1}", s-3*V-cuts[i])

# Sparse columns. Use s >= 2, G >= 25s and k >= 3(G-3s).
s = 2+r
G = 25*s+g
k = 3*(G-3*s)+u
nonnegative("dense extra group labels", 2*(G-s+b)-(b+s))
nonnegative("ratio <= 12/11", 12*(G-3*s)-11*(G-s))
nonnegative("rounding <= 2k/33", 6*k*s-33*(G-s))
identity("first sparse gap coefficient", F(1, 2)-F(4, 11)-F(2, 33), F(5, 66))
nonnegative("first sparse gap", 5*k/66+F(1, 2)-s-k/17)
nonnegative("sparse gap vs row", k/17-s)
nonnegative("at least 17 groups", M-3*16-1)
identity("index separation", (4*s+2*t+b)-(s+t+b), 3*s+t)
N, Q = 2*G+e-5*s-3*t, G-4*s-2*t
identity("independent anchors", N-Q+1-s, G-2*s-t+e+1)
identity("matching margin", 2*(G-2*s-t)-G, Q)
identity("last singletons", N-2*Q, 3*s+t+e)
nonnegative("large matching coefficient", G/2-5*s)
identity("gain after t triples", (G-2*s-t)*(1+j/5)-(G-2*s-t+j*s),
         j*(G-2*s-t-5*s)/5)
identity("division remainder", G-2*s-t+j*s-(G-3*s), (j+1)*s-t)

print(f"Note 37: {len(checked)} symbolic checks passed.")
