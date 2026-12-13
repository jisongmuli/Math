"""Symbolic margin checks for note 08. Requires SymPy.

No orders, trees, radius tables or values of d are enumerated.  This is
only algebra; the geometric arguments and the cited lemmas are separate.
"""
from sympy import Poly, Rational, expand, symbols


X, Y = symbols("X Y", nonnegative=True)
d = 1 + Y
R = 10*d + 33 + X
L = R + d
N = L + 1
checks = []


def check(name, margin, *, strict=True):
    poly = Poly(expand(margin), X, Y)
    if any(c < 0 for c in poly.coeffs()) or (strict and poly.TC() <= 0):
        raise AssertionError((name, poly.as_expr()))
    checks.append(name)


def equal(name, left, right):
    if expand(left - right) != 0:
        raise AssertionError((name, expand(left - right)))
    checks.append(name)


check("tour", R - 3 - 10*(d + 3), strict=False)
check("independent cover", R - 2*(R/5 + 3))
check("core repair", 3*R/5 - 8 - 2*d)
check("two small charges", 2*R - 8 - (R + 2*d))
check("entry marks", R - 9*d - 6)
slope = (L - 5)*(R - 1) - 2*N*d
base = (L - 5)*(4*R + d - 6) - 2*N*(N + 7*d)
check("slope in p", slope)
equal("p=6 expansion", base, 55*d**2 + 562*d + 1216 + (27*d + 102)*X + 2*X**2)
check("p>=6", base)
check("no short triple for p<=4", (L - 17)/2 - 5*d)
check("no short quadruple", 2*(L - 5) - N - 6*d)
check("participant minimum", L - 6*d - 6 - R/2)
check("participant count", 6*R - (5*R + 6*d + 1))
check("triple size bound", (d - 16)/2 - (6*d - (L - 17)/2), strict=False)
check("triple sum vs zero", R - d - 7)
check("triple sum vs nine groups", R - d - 7 - 9*(d - 16)/2)
check("short intersection graph", (L - 5)/2 - 5*d - 4)
check("p=3 or 4", R - 11 - 25*d/3)

# u is an integer floor with denominator 3.
u_low = (R - 2*d - 8)/3
u_high = (R - 2*d - 6)/3
check("short heights", R - (L + 5)/2 - (u_high + 3))
check("nonnegative lower end", u_low - 9)
check("at most three forbidden heights", 2*(u_low - 8) - 3*d)
check("giant height lower bound", u_low - 5 - 2*d)
check("omitted charges", R - (2*u_high + 3*d))
check("third giant", (d - 10)/3 - (3*d - u_low + 5), strict=False)
check("black and white count", N - (2*d + 1 + 7*(d - 10)/3))
check("shadow restoration", R - 8 - (2*d + 3*u_high - 2), strict=False)
check("single exception", R - 7*d)
check("double exception for q=3", R - 4*d + 2 - 6*d)
check("double exception for q=4", R - 5*d + 2 - 5*d)

# 1 <= d < 10 gives u-5-3d >= (10-d)/3 > 0.
check("improved window", u_low - 5 - 3*d - (10 - d)/3, strict=False)
small_c = Rational(14, 3)
c = Rational(23, 3)
equal("improved radius", R - u_low + 2, 2*L/3 + small_c)
equal("general radius", R - u_low + 5, 2*L/3 + c)
check("triple threshold in improved window", L - 9*d - 3*small_c - 18)
check("triple threshold for d>=10", (L - 9*d - 3*c - 18).subs(Y, Y + 9))
check("q=3 triple", N - 10*d - 4)
check("q=3 no triple", 2*R + d - (4*L/3 + 2*c + 4 + 6*d) - (d + 8)/3, strict=False)
check("q=4 positive excess", R - 7*d - 4)
upper = 2*(2*L/3 + c) + (L + 5)/2 + 3 + 3*d - 2*N
equal("unique triple", upper, 3*d - L/6 + 2*c + Rational(7, 2))
check("q=4 contradiction", R - 7*d - 4 - upper)

print(f"Verified {len(checks)} symbolic checks for note 08.")
