"""Symbolic bounds for notes 12-14. Requires SymPy.

No trees, parameter values, or label assignments are enumerated. The
geometric arguments and the discrete choices are separate proof steps.
"""
from sympy import Poly, expand, symbols


k, L, r, t, F, delta, e, d, D, q, h, b, i, N, J, u, beta = symbols(
    "k L r t F delta e d D q h b i N J u beta"
)
x, y, z = symbols("x y z", nonnegative=True)
checks = []


def equal(name, lhs, rhs):
    residual = expand(lhs - rhs)
    if residual != 0:
        raise AssertionError((name, residual))
    checks.append(name)


def nonnegative(name, expr, strict=False):
    poly = Poly(expand(expr), x, y, z)
    if min(poly.coeffs()) < 0 or (strict and poly.TC() <= 0):
        raise AssertionError((name, poly.as_expr()))
    checks.append(name)


# 12. With L=11a+b, the first term is 2a+1. For a>=9
# the other two floors are at least this large.
a = x + 9
nonnegative("first cap vs fifth", 11*a+y - 4 - 5*(2*a+1))
nonnegative("first cap vs quarter", 11*a+y - 9 - 4*(2*a+1))
nonnegative("q gate", 11*a+y-11*(a-z))
equal("one-arm sum", k+delta-r+2*r, k+delta+r)
equal("two single charges", delta+t-r+2*r, 2*delta+1-(delta+1-t-r))
equal("true edge budget", e+t-F+2*F, 2*e+1-(e+1-t-F))
nonnegative("single threshold margin",
            (L-delta-1-(L+2+2*delta)/2).subs(L, 4*delta+9+x), True)
nonnegative("two-arm threshold margin",
            (L-delta-1-(delta+1)).subs(L, 5*delta+4+x).subs(delta, 5+y), True)

# 13. Compare the two lower bounds for the union of the balls.
equal("overlap average", (D*N+beta+D*N+J*(2*u+1)/2-beta)*2,
      4*D*N+J*(2*u+1))
equal("three-per-group", ((N-3*q)/2)*(2*u+1)/4, (N-3*q)*(2*u+1)/8)
nonnegative("third of D", (4*(2*b-1)-(3*b+1)).subs(b, 1+x))
equal("station start", 2*(D-b)-(D+b-1), D+1-3*b)
equal("four-piece start", 2*(D+q+2*i-i)-1-(2*q+2*D-1), 2*i)
equal("three-piece start", 2*(D+2*b-b)-1-2*(D+b-1), 1)
equal("later groups", 2*(D+2*q+i-(q+i))-1, 2*D+2*q-1)
equal("three-piece handoff", D-b+3*b+2*(q-b), D+2*q)
equal("label count", D-b+(k-d)+b+h, k+(D+h-d))
gap = D*(k-d-9*q)-32*(D*(d+6*q)+h*(6*q+2*D))
lower = D*(k-d-6*q)+D*(k-d-9*q)/32+h*(k-6*q-2*D)
equal("local counting", lower-(D+h)*k, gap/32)
equal("failure lower bound", gap-(D*(k-234*q)-256*h*q),
      33*D*(q-d)+64*h*(q-D))
equal("separation ratio", ((d-h)*(k-234*q)-256*h*q),
      d*(k-234*q)-h*(k+22*q))
nonnegative("no remote vertices", (256-10-32*7)*(x+1), True)
nonnegative("half remote vertices", (512-10-32*15)*(x+1), True)
nonnegative("linear example", 258**2-256*(258+1), True)
equal("square order", d**2+(k-d)*d+(k-d)*k, k**2)
equal("net loss", k-4*q-(2*q-1), k-6*q+1)

# 14. Put d=2+x, k=16d^2+y in the last-path argument.
p = k-d
B = d**2-1
equal("off-path budget", d*k-1-d*p, B)
equal("same group diameter", 2*(p+2*B-(k-1-2*B)), 8*B-2*(d-1))
nonnegative("split level", (k-1-2*B-(2*B+1)).subs(k, 16*d**2+y).subs(d, 2+x), True)
nonnegative("single-ball group", (2*p-8*B).subs(k, 16*d**2+y).subs(d, 2+x))
equal("remaining vertices", d*k-d*((k-2)+1), d)
equal("all far directions", 234*q+256*(d-1)*q, (256*d-22)*q)
nonnegative("two paths from the hull",
            ((d+1)*(k-6*q)-d*k).subs(k, 256*d*q+x).subs({d:1+y, q:1+z}), True)
nonnegative("hull size", (k-d-12*d*q).subs(k, 256*d*q+x).subs({d:1+y, q:1+z}), True)
print(f"Verified {len(checks)} symbolic checks for notes 12 through 14.")
