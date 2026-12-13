"""Exact polynomial checks for notes 10 and 11. Requires SymPy.

These checks concern symbolic inequalities, not individual values of k,
trees, choices of targets, or the geometric and combinatorial arguments.
"""
from sympy import Poly, Rational, expand, symbols


L, q, j, t, f, v = symbols("L q j t f v")
x, y, z = symbols("x y z", nonnegative=True)
checked = []


def equal(name, lhs, rhs):
    if expand(lhs - rhs) != 0:
        raise AssertionError((name, expand(lhs - rhs)))
    checked.append(name)


def positive(name, expr, *, weak=False):
    poly = Poly(expand(expr), x, y, z)
    if any(c < 0 for c in poly.coeffs()) or (not weak and poly.TC() <= 0):
        raise AssertionError((name, poly.as_expr()))
    checked.append(name)


s = L - 2*q
C = L*(q + 1) + q
D = (q+t)*(L+1-j-t) + j*(j-1) - C - f
Dp = D - (L-q-j-t)
equal("available budget", (L+1)**2 - 1 - (L-q)*(L+1), C)
equal("single-arm exception", q*(L+1) + s*(q+1) - C, q*(s-2))
equal("second assignment", Dp, (q-1+t)*(L+1-j-t) + j*(j-1) + q+1 - C - f)
equal("quadratic curvature", D.diff(t, 2), -2)
equal("second curvature", Dp.diff(t, 2), -2)
equal("smallest weight", 2*q**2 + (L-2*q)*(q+2) - C - f, L-5*q-f)
equal("excess after moving", C + f - (L-q)*(q+1), f+q**2+2*q)
equal("remaining tasks", j*(L-j-q-1) - (L-q-2), (j-1)*(L-q-2-j))

# delta <= (2L-1)/11. L-5*delta is integral and strictly greater than 3.
dmax = (2*L-1)/11
positive("integer gap", (L-5*dmax-3).subs(L, 33+x))
positive("one-arm pair fit", (L/2-2*dmax-Rational(9, 2)).subs(L, 33+x))
positive("one-arm threshold", (L-dmax-1-(L+2+2*dmax)/2).subs(L, 33+x))
positive("pivot with e=4 exists", ((L-4)/2-3).subs(L, 33+x))
positive("move by two", (L-3-L/2-3).subs(L, 33+x))

# Section 4.3.  L >= 5q+4, q >= 3 and 2f <= L-q.
def middle(expr):
    return expr.subs(f, (L-q)/2).subs(L, 5*q+4+x).subs(q, 3+y)


left = L-f-2*q-2 + j*(L-j-2*q-6)
right = 2*L-f-8*q-1 + v*(L-3*q+2) + v**2
equal("middle lower endpoint", D.subs(t, j+2), left)
equal("middle upper endpoint", D.subs({t:s-1, j:q-1-v}), right)
equal("one split", D.subs({t:s-1, j:q, f:1}), L-5*q-3)
equal("many splits", D.subs({t:s-2, j:q}), 2*L-f-7*q-6)
positive("middle lower constant", middle(L-f-2*q-2))
positive("middle lower slope", middle(L-3*q-6))
positive("middle upper margin", middle(right.subs(v, z)))
positive("one split margin", middle(L-5*q-3))
positive("many splits margin", middle(2*L-f-7*q-6))

# Section 4.4.  Use L >= 33 and q <= L/11 in decreasing affine margins.
def small(expr):
    return expr.subs(f, (L-q)/2).subs(q, L/11).subs(L, 33+x)


upper = L-f-6*q+1 + v*(L-3*q+2) + v**2
equal("no low failures", Dp.subs({t:3, j:0}), L-f-2*q-3)
equal("small lower endpoint", Dp.subs(t, j+2), j*(L-j-2*q-4)-q-f)
equal("small upper endpoint", Dp.subs({t:s, j:q-1-v}), upper)
equal("all low failures", D.subs({t:s-1, j:q}), L-f-5*q-2)
positive("zero low margin", small(L-f-2*q-3))
positive("nonzero low margin", small(L-4*q-4-f))
positive("small upper margin", small(upper.subs(v, z)))
positive("all low margin", small(L-f-5*q-2))
positive("reassignment margin", small(L-5*q-f))

# The gap in the four-target set inequality is an intersection size.
# Subscripts of length two and three denote intersection sizes.
h1, h2, h3, h12, h13, h23, h123 = symbols("h1 h2 h3 h12 h13 h23 h123")
union = h1+h2+h3-h12-h13-h23+h123
equal("side overlap", h1+h2-h12 + h1+h3-h13 - h1 - union, h23-h123)
print(f"Verified {len(checked)} symbolic checks for notes 10 and 11.")
