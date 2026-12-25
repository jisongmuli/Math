"""Symbolic checks for note 23. Requires SymPy. No enumeration."""
from sympy import Poly, Rational, expand, symbols

k, d, N, u, A, e = symbols("k d N u A e")
x, y, z = symbols("x y z", nonnegative=True)
checks = []


def equal(name, lhs, rhs):
    if expand(lhs-rhs) != 0:
        raise AssertionError((name, expand(lhs-rhs)))
    checks.append(name)


def positive(name, expr):
    poly = Poly(expand(expr), x, y, z)
    if min(poly.coeffs()) < 0 or poly.TC() <= 0:
        raise AssertionError((name, poly.as_expr()))
    checks.append(name)


def scaled(expr):
    return expr.subs(k, 30*d+x).subs(d, 1+y)


h, g = 2*d, 3*d
p = k-10*d+1
B = k/2-2*d
positive("long height", scaled(B))
positive("second phase density", scaled(p-2*k/3))
equal("last low radius", h+g-1+p-1, k-h-g-1)
equal("allocated intervals", p+h+g+(h+g-1), k)
equal("reach for assigned index", k-h-g-x, k-1-(h+g-1+x))
equal("two-target diameter", 2*k-2*(k-x), 2*x)
equal("long piece cap", 2*(k-B-2*d), k)
equal("positive probability bound", (2*(e-h)+1)*h/2, d*(2*(e-2*d)+1))
equal("expected residual", ((N-2*A/k+4*d*N/k)*k).subs(N,k+u).expand(),
      k**2+u*k-2*A+4*d*k+4*d*u)
rhs = u*k+14*d*k+4*d*u-2*k
equal("failure inequality", ((N-2*A/k+4*d*N/k-(k-10*d+2))*k).subs(N,k+u).expand(),
      rhs-2*A)
equal("order deficit", k**2-((k+u)*k-A), A-u*k)
equal("slack bound", rhs/2-u*k, 7*d*k-(k/2-2*d)*u-k)
positive("deficit margin", scaled(17*(k-4*d)-14*k))
positive("path mass margin", scaled(12*d*k-(7*d*k+10*d*B-k)))
equal("fixed fraction", 1-Rational(12,3000), Rational(996,1000))
print(f"Verified {len(checks)} symbolic checks for note 23.")
