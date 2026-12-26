"""Algebra for note 27. This does not search over trees or integer parameters."""
from sympy import Rational as Q, expand, symbols

r, t, g, b, x, z, j, k, i, u, v = symbols("r t g b x z j k i u v")
R, T, h, d, delta, a, m, eps = symbols("R T h d delta a m eps")
A, B, L, D, F, S = symbols("A B L D F S")
checks = []


def same(name, lhs, rhs):
    diff = expand(lhs-rhs)
    if diff != 0:
        raise AssertionError((name, diff))
    checks.append(name)


def nonnegative(name, expr):
    polynomial = expand(expr).as_poly(x, u, v)
    if any(c < 0 for c in polynomial.coeffs()):
        raise AssertionError((name, expr))
    checks.append(name)


same("extra edges over 26B", r*(t+2)-g-r*(t+1), r-g)
same("three-layer threshold", r*(r-2+2), r**2)
same("cut with an extra root", (k+1)*(k-1), k**2-1)
same("excluded endpoint", r*(r-1+2)-(r**2+1), r-1)
same("sorted demands", i*(r-i+1)-r, (i-1)*(r-i))
same("backtrack budget", R*(T+2)-1-(h-1)-(R+delta)*(T+1),
     R-delta*(T+1)-h)
same("backtrack distances", h+T+R-delta*(T+1)-h, R-delta-(delta-1)*T)
same("three separated targets", t+2*(z+1)-(t+2*z+1), 1)
same("outer part of hull", A+B+L-A/2, (A+B+2*L)/2+B/2)
same("middle part of hull", A+B+L-(A+B)/4-L/2, (A+B+2*L)/4+(A+B)/2)
same("hull rounding", (4*z+2)/4+(4*z-2)/2, 3*z-Q(1,2))
nonnegative("large pair margin", (3*z-(2*z+1)-1).subs(z,2+x))
same("zero depth base", 2*i*(r-i+1)-2*r, 2*(i-1)*(r-i))
same("aggregate removal", r*(t+2)-1-g-(t+r+1-g), (r-1)*(t+1)-1)
same("more groups than radii", r*(t+2)-1-g-(r+delta)*t, 2*r-g-1-delta*t)
same("short groups", t+(r-t-2), r-2)
same("many long groups", 2*(r-g)-1-(2*r-g-1-delta*t), (delta-1)*t+(t-g))
same("leftover demands", j*(z-j+1)-2*(z-1), (j-2)*(z-j-1))
same("depth gap of two", 2*r-g-1-delta*(r-2), r+1-g-(delta-1)*(r-2))
nonnegative("two roots with unit demands", (r-1-(2*(r-2)-1)).subs(r,4+x)*(-1))
nonnegative("forced sharing", (r+1-(r+1-g)/2-g-1).subs(g,r-1-x))
same("at least two extra groups", 2*r-g-1-delta*(r-2), 3-g-(delta-2)*(r-2))
same("loss with simultaneous pruning",
     (g+m*(t+R)+(d+eps-1)*a-(r*(t+2)-R*(T+2))).subs({r:R+m,T:t-d}),
     g-2+eps*a+(m-1)*(a-2)+(m-d)*(R-a))
nonnegative("single root compensation", (-1+a).subs(a,2+x))
nonnegative("multiple roots", (g-2).subs(g,2+x))
nonnegative("number of retained groups", ((m-1)*(a-2)).subs({m:1+x,a:2+u}))
nonnegative("low depth cutoff", ((m-d)*(R-a)).subs({m:d+x,R:a+u}))
same("higher starting layer", r-1-(d+1)-T, r-2-d-T)
same("last job budget", (r*(t+2)-1-g-b*t).subs(r,b+z),
     (z+2)*b+z**2-g-1-z*(b+z-2-t))
same("two low labels", (2*z+2)*b-((z+2)*b+z**2-g-1), z*(b-z)+g+1)
same("last job when z = 1", ((z+2)*b+z**2-g-1).subs(z,1), 3*b-g)
same("single-root shift", r**2-2-r-(r-1), (r-1)**2-2)
same("number of unit groups", 2*r-(2*r-g-1), g+1)
same("remaining assignments", (j+1)*(r-j), 2*r-2+(j-1)*(r-2-j))
same("shifted root cost", F+1-(D-t), F-D+t+1)
same("one component, three levels", r**2-1-(r-1), r**2-r)
same("partition threshold", F-g*(r+1)+g*(t+1), F-g*(r-t))
same("partition depth difference", k+u-((k-h)+1), h+u-1)
print(f"Verified {len(checks)} symbolic checks for note 27.")
