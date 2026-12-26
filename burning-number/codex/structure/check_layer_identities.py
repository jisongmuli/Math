"""Check algebra in notes 24-26 using SymPy, with no size or tree search."""
from sympy import Poly, Rational as Q, expand, symbols

x, y, z = symbols("x y z", nonnegative=True)
k, r, t, m, a, h, u, b, d, i, l, v, j = symbols("k r t m a h u b d i l v j")
checks = []


def equal(name, lhs, rhs):
    diff = expand(lhs - rhs)
    if diff != 0:
        raise AssertionError((name, diff))
    checks.append(name)


def positive(name, expr):
    poly = Poly(expand(expr), x, y, z)
    if min(poly.coeffs()) < 0 or poly.TC() <= 0:
        raise AssertionError((name, poly.as_expr()))
    checks.append(name)


equal("layer loss after clearing denominator",
      b*(b-1) + b*r*(r-1) - (b-1)*r*(r+1), (b-r-1)*(b-r))
equal("loss at next smaller group count",
      (r-b+1)*(r-b+2)-(r-b)*(r-b+1), 2*(r-b+1))
equal("first equality type", (m+1)*m, m*(m+1))
equal("fork at final step", m*((m-1)+2), m*(m+1))
positive("loss for insufficient groups", (x+2)*(x+3)-(x+1)**2)
equal("a-step loss times m", a*a**2, a**3)

M = k-2*h-u+1
D, w = k-h+1, h+u-1
equal("terminal depth", D+w, k+u)
equal("cut depth", D-M, h+u)
equal("last radius", w+M-1, k-h-1)
q, s = M-2*a+1-2*(h-1), M-a+1
equal("remaining branches", q, k-4*h-u-2*a+4)
equal("branch size", s, k-2*h-u-a+2)
equal("deficit from square", k**2-1-M*(M+1),
      2*k*(2*h+u) - 3*k - (2*h+u-1)*(2*h+u-2)-1)
positive("cutoff for k >= 1000", (Q(998,1000)*k+1-2*(k/6+1)).subs(k,1000+x))
positive("cubic gap", Q(1,216)-Q(1,250))
positive("branch proportion", Q(2,3)-Q(4,1000)-Q(66,100))
positive("depth proportion", Q(5,6)-Q(2,1000)-Q(83,100))
equal("retained edge", 1+(v-1-r), v-r)
positive("note 23 transfer", (14*h*k-12*h*k-k-17*h).subs(k,30*h+x).subs(h,1+y))
C = 2*10**10
P = 10**32
positive("second cutoff", ((1-Q(3,P))*k+1-2*(k/C+1)).subs(k,P+x))
positive("second cubic gap", Q(1,C**3)-Q(6,P))
equal("upper bound for short core", k*((k-q)+(k-s))-(k**2-q*s), (k-q)*(k-s))
positive("core length coefficient", Q(16,10**11)-Q(8,P)-Q(3,C))
positive("Dot threshold",
         ((Q(99,100)-Q(80,99))*k-5*10**9).subs(k,P+x))

equal("sorted demands", i*(l-i+1)-l, (i-1)*(l-i))
equal("removal", t+(r-b)+1+b-1, t+r)
equal("first threshold", (r+1)*t-r*(t-1), r+t)
equal("second threshold", r*(t+1)-(r-1)*t, r+t)
equal("extra branches", r*(t+1)-1-(r+d)*t, r-d*t-1)
equal("merge reach", r-d-(t+r-d*t-1), (d-1)*(t-1))
equal("remaining budget", r-j-1-(r-d*t-1), d*(t-1)+(d-j))
equal("two layers first threshold", (r+1)*(r-1), r**2-1)
equal("two layers second threshold", r*((r-1)+1), r**2)
equal("two layers obstruction cost", 1+r*r, r**2+1)
equal("upper depth after cutting", k+u-(h+u), k-h)
equal("outside-edge budget", k**2-1-(k-h+1)*M,
      (3*h+u-2)*k-(h-1)*(2*h+u-1)-1)
equal("variable-depth average loss",
      b*(b-1)+b*r*(t-1)-(b-1)*(r+1)*t, (b-t)*(b-r-1))
equal("high group count loss", t+b-1-(r+t), b-r-1)
equal("residual forest bonus", (r-1)*t-r*(t-1), r-t)
equal("gain in threshold before adding deep edges", (r+1)*t-t*(t+1), (r-t)*t)
print(f"Verified {len(checks)} symbolic checks for notes 24 through 26.")
