"""Check the algebra of note 29, including the endpoint x = r."""
from sympy import Rational as Q, expand, symbols

r, M, c0, i, j, P, A, B, L, k = symbols("r M c0 i j P A B L k")
a, b, u, D, E, G, nu, eps, d = symbols("a b u D E G nu eps d")
y, w, v = symbols("y w v", nonnegative=True)
checks = []


def same(name, lhs, rhs):
    diff = expand(lhs-rhs)
    if diff != 0:
        raise AssertionError((name, diff))
    checks.append(name)


def nonnegative(name, expr):
    poly = expand(expr).as_poly(y, w, v)
    if any(c < 0 for c in poly.coeffs()):
        raise AssertionError((name, poly.as_expr()))
    checks.append(name)


same("difference from 24B", r*(c0+1)+c0-(r-1)*(c0+1), 2*c0+1)
same("outer projection", A+B+L-A/2, (A+B+2*L)/2+B/2)
same("outer projection margin", (4*P+2)/2+(2*j+1)/2-P-2*j-Q(3,2), P-j)
same("inner projection", A+B+L-((A+B)/4+L/2), (A+B+2*L)/4+(A+B)/2)
same("inner projection rounding", (4*P+2)/4+(4*j+2)/2, P+2*j+Q(3,2))
same("paired high", 2*(r-1-i)+1-r, r-1-2*i)
same("paired low", r-1-i+2*i+1, r+i)
same("single ordering", i*(r-i+1)-r, (i-1)*(r-i))
same("large minimum", (r-P)*(P+1)-(r-c0)*(c0+1), (P-c0)*(r-P-c0-1))
same("unpairable lower bound", P+2*(a-1)+2, P+2*a)
c = a+b
h = 2*a+u
z = D+u
s = z+E
n = h+nu
e = eps+D
p = 2*b+a+e
x = p+h
R = p+n
p_i = p-k-1-d
same("remaining cap", R-x, nu)
same("index rule with k = b - i", p_i.subs(k,b-i)+1-i, c+e-d)
same("pair first threshold", 2*p_i+1-x, p-1-2*d-h-2*k)
same("pair second threshold", p_i+2*(a+k)+1-x, k-d-u)
same("eligible range", p-1-2*d-h-(2*b-1-z-a), eps+2*(D-d))
same("eligible upper bound", (2*b-1-z-a)-2*(b-1-E), 2*E+1-z-a)
same("bonus over minimum", x-p_i-1, k+h+d)
same("arithmetic progression", G*(z+h)+G*(G-1)/2, G*(2*z+2*h+G-1)/2)
lb = n*x+b*(p+1)-b*(b+1)/2+(c+e-D)*D+G*(z+h)+G*(G-1)/2
f = b*z-b*(b+1)/2+h**2-a**2-2*a+1+h*D-z+G*(z+h)+G*(G-1)/2
same("full first-failure budget", lb-(R-1)*(c+1),
     f+nu*(b+h-1+D)+eps*(n-a-1+D))
same("no gap at the cap", (lb-(R-1)*(c+1)).subs(nu,0),
     f+eps*(h-a-1+D))
same("epsilon coefficient", n-a-1+D, a+u-1+D+nu)
same("concave side curvature", expand(f.subs(G,0)).coeff(b,2), -Q(1,2))
same("linear side curvature", expand(f.subs(G,b-s)).coeff(b,2), 0)
same("linear side slope", expand(f.subs(G,b-s)).coeff(b), z+h-E-1)
same("floor to ceiling", z+h-E-1, (z+a-E)+a+u-1)
same("zero endpoint", f.subs({b:0,G:0}), 3*a**2-2*a+4*a*u+u*(u-1)+1+(h-1)*D)
at_s = z**2-E**2+(2*h-3)*z-E+6*a**2+4*a*u-4*a+2
same("other endpoint", 2*f.subs({b:s,G:0}), at_s)
end_lower = Q(3,4)*z**2+(Q(7,2)*a+2*u-Q(7,2))*z+Q(23,4)*a**2+4*a*u-Q(9,2)*a+2
same("relax rounding", at_s.subs(E,(z+a)/2), end_lower)
nonnegative("at least one spare", (end_lower-2).subs({a:1+y,u:w,D:v}))
same("no spares", end_lower.subs(a,0), Q(3,4)*(z-1)**2+Q(5,4)+2*(u-1)*z)
same("square forest margin", r**2-M*r, (r-M+1)*(r-1)-(M-1))
same("single center cap", 2*k-1-k, k-1)
same("single center total", k**2-2*k+2*M-M*k, (k-M)*(k-2))
same("unused edges", k**2-1-(2*(k-M)-1), k**2-2*k+2*M)
print(f"Verified {len(checks)} symbolic checks for note 29.")
