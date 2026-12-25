"""Polynomial checks for notes 15-18. Requires SymPy.

The geometric, induction, and allocation arguments are in the manuscripts.
All inequalities here use symbolic substitutions, not sampled instances.
"""
from sympy import Poly, Rational, expand, symbols

k, d, m, r, s, h, D, q, j, e, a, i = symbols("k d m r s h D q j e a i")
x, y, z = symbols("x y z", nonnegative=True)
checks = []


def identity(label, lhs, rhs):
    residual = expand(lhs - rhs)
    if residual != 0:
        raise AssertionError((label, residual))
    checks.append(label)


def bound(label, expr, strict=False):
    poly = Poly(expand(expr), x, y, z)
    if min(poly.coeffs()) < 0 or (strict and poly.TC() <= 0):
        raise AssertionError((label, poly.as_expr()))
    checks.append(label)


# 15. Fixed root, then a new root for arbitrary targets.
def linear(expr):
    return expr.subs(k, 32*d+x).subs(d, 2+y)


A = k-3
B = 2*s+d-1
identity("fixed root surplus", s*(k-1)+d-1-s*A, B)
bound("fixed root fork", linear((A-4*B-1).subs(s, d)), True)
bound("fixed root diameter", linear((k-2-8*B-1).subs(s, d)))
A1 = k-2
B1 = s+d-1
L = A1-2*B1-2*d
identity("rerooted surplus", s*(k-1)+d-1-s*A1, B1)
identity("rerooted diameter", 2*(A1+2*B1-L+2*B1), 12*B1+4*d)
identity("shallow targets", L+A1+2*B1, 2*k-4-2*d)
bound("rerooted fork", linear((L-4*B1-1).subs(s, d)), True)
bound("rerooted diameter margin", linear((k-3-12*B1-4*d).subs(s, d)))
rmin = k-1-m
identity("large cut", (m+1)*(k-1)+d-(2*rmin+2), m*(k-2)-(k-3*m-d+1))
bound("strict large cut", linear((k-3*m-d+1).subs(m, d-1)), True)
bound("decrement both parameters", linear(k-1-32*(d-1)))
identity("remove smallest", k-1-(m-1), rmin+1)
identity("remove largest", (k-1)-1-(m-1), rmin)
identity("packing radius", 2*(k-3)+1, 2*(k-1)-3)

# 16. The repeated edge always has a shallow lower endpoint.
identity("core order", d*(k-1)+d, d*k)
bound("shallow endpoint", linear((2*B-(A+2*B-(k-1))).subs(s, d)), True)
identity("two short segments", 2*(k-2), 2*k-4)
identity("mixed segments", k-2+k-1, 2*k-3)
identity("next anchor", 2*(i+1)-2*1-1, 2*i-1)
identity("third group extra radius", 2+(k-1), k+1)
identity("two groups remaining", k-2-(k-d+1)+1, d-2)
identity("three groups remaining", k-3-(k-d+1)+1, d-3)
bound("minimum label with two short tasks", linear(2*(k-d-1)-8*(3*d-1)))

# 17. Movement within a group, the triple start, and the far zone.
identity("move toward hub", j+a-(e-j-1)+a, 2*j+1+2*a-e)
identity("move inside piece", j+a+j+1-e+a, 2*j+1+2*a-e)
identity("pair handoff", 2*j+1+(2*(i-j)-1), 2*i)
identity("two tail layers", D+1+D-1, 2*D)
identity("full double arm", k-D+D, k)
identity("triple handoff", (D-1)+3+2*(q-1), D+2*q)
identity("four arm handoff", D+3*q+6*q, D+9*q)
bound("cubic threshold", 162**2-160*(162+1))
bound("cubic surplus", ((160*d*q-d-17*q)/8-15*d*q).subs({d:1+x, q:1+y}), True)
bound("cubic hull", (160*d*q-d-96*d*q).subs({d:1+x, q:1+y}), True)
bound("cubic inward payment", (q-D).subs(q, 3*D+x).subs(D, 1+y))
bound("cubic outward payment", (q-3*D+2+j).subs({q:3*D+x, j:y}))

# 18. d >= 1, k >= 1024*d**2, 32*d <= q <= k/31.
def quadratic(expr):
    return expr.subs(k, 1024*d**2+x).subs(d, 1+y)


bound("round up q", quadratic(k/31-k/32-1))
bound("priority width", quadratic(k/2-12*k/31), True)
bound("priority ordering", (12*q-80*d).subs(q, 32*d+x).subs(d, 1+y))
bound("far ball on hull", quadratic((d+1)*(k-80*d)-d*k), True)
bound("small hull", quadratic(k-d-640*d**2), True)
bound("near group inward", (32*d-(12*d+2*D+j)).subs({D:d, j:12*d}).subs(d, 1+x))
bound("near group outward", (32*d-(12*d+4*D-2)).subs(D, d).subs(d, 1+x))
bound("separated leftovers", quadratic(k-99*d-k/3-36*d-4))
Nmin = k-99*d-2*m
cost = D*Nmin+(Nmin-36*d)/8+6*d*m+h*(k-86*d)
identity("isolated pairs", cost, (D+h)*k+(k-135*d)/8-99*d*D-86*d*h
         +m*(6*d-2*D-Rational(1, 4)))
bound("isolated pair gain", (6*d-2*d-Rational(1, 4)).subs(d, 1+x), True)
bound("triple contradiction", quadratic((k-135*d)/8-99*d**2), True)
bound("second wave size", quadratic(k/2-79*d-3*k/31), True)
identity("first gap with near pairs", (D+44*d)-32*d, D+12*d)
identity("first gap with triples", (D+24*d)-12*d, D+12*d)
bound("big label count", (4*q-35*d-2*q).subs(q, 32*d+x).subs(d, 1+y))
bound("big label radius", quadratic(k-8*k/31))
identity("label conservation", (k-d)+i+h+(D-i), k+(D+h-d))
print(f"Verified {len(checks)} symbolic checks for notes 15 through 18.")
