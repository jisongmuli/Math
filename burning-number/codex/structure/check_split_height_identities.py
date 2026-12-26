"""Symbolic checks for note 28. No sampling of orders, trees, or cases."""
from sympy import expand, symbols

r, t, g, b, j, p, x, z, w, k, h, U = symbols("r t g b j p x z w k h U")
G, C, v, X, q, a, m, d, R, T, L, u, s = symbols("G C v X q a m d R T L u s")
y, l, n = symbols("y l n", nonnegative=True)
checks = []


def same(name, lhs, rhs):
    diff = expand(lhs - rhs)
    if diff != 0:
        raise AssertionError((name, diff))
    checks.append(name)


def nonnegative(name, expr):
    poly = expand(expr).as_poly(y, l, n)
    if any(c < 0 for c in poly.coeffs()):
        raise AssertionError((name, poly.as_expr()))
    checks.append(name)


same("four-layer vertex count", k*((k-2)+2)-1, (k-1)*(k+1))
same("four-layer height", k+3-2, k+1)
same("all roots used", r*(t+2)-1-r-r*t, r-1)
same("individual sorted costs", j*(r-j+1)-r, (j-1)*(r-j))
same("one-edge split compensation", 2*v-(t+1)-(t-1), 2*(v-t))
same("ordinary equality", 2*(t+p)-t-(t+2), 2*p-2)
same("one-step saving", r*(t+2)-1-g-(t+r+1-g), (r-1)*(t+1)-1)
same("root budget", (t+r-g)-t, r-g)
same("surplus groups", r*(t+2)-1-(g+C)-(r+q)*t,
     2*(r-g)-1-C-(t-g)-(q-1)*t)
same("sibling gap", 2*r-g-C-1-t, (r-g)+(r-t)-1-C)
same("small total residual", 2*z-1-z, z-1)
same("remaining sorted costs", j*(z-j+1)-2*(z-1), (j-2)*(z-j-1))
same("two-layer gap", 2*r-G-1-q*(r-2), r+1-G-(q-1)*(r-2))
same("two repeated directions", r+1-(r+1-G)/2-G, (r+1-G)/2)
same("at least two extra groups", r+1-G-(q-1)*(r-2), 3-G-(q-2)*(r-2))
same("zero direction count", (r+1)-(r+1-G)+(3-1), G+2)
nonnegative("unit costs with two roots", (2*(r-3)+1-(r-1)).subs(r,4+y))
same("threshold for first failed rank", r-(m+1)+1, r-m)
same("count after deep cut",
     (G+m*(t+R)+s+(d-2)*a+u+L-r*(t+2)+R*(T+2)).subs({r:R+m,T:t-d}),
     G-4+u+s+L+(d-2)*(a-2)+(m-d)*(R-2))
nonnegative("first nonnegative product in deep cut", ((d-2)*(a-2)).subs({d:2+y,a:2+l}))
nonnegative("second nonnegative product in deep cut", ((m-d)*(R-2)).subs({m:d+n,R:2+l}))
same("count after one-layer cut",
     (g+m*(t+R)+s-r*(t+2)+R*(T+2)).subs({r:R+m,T:t-1}),
     g-2+s+(m-1)*(a-2)+(m-1)*(R-a))
same("one-layer cut residual terms", (m-1)*(a-2)+(m-1)*(R-a), (m-1)*(R-2))
same("shift preserved minimum", (t+1)-(d+1), t-d)
same("new maximum when d = m", r+1-m, (r-m)+1)
same("one root, one split compensation", 2+u+(a-u)-4, a-2)
same("last group budget", (r*(t+2)-1-G-b*t).subs(r,b+z),
     (z+2)*b+z**2-G-1-z*(b+z-2-t))
nonnegative("minimum surplus above 2z+1 groups",
            ((z-1)*b-z**2).subs(b,z+2+l).subs(z,2+y))
same("small number of groups", (b+z-g).subs({b:z+1,g:1}), 2*z)
same("last two balls", t+2*z, (t-1)+2*z+1)
same("last four vertices", t+2-(t-1)+1, 4)
same("last three vertices", t+1-(t-1)+1, 3)
same("number of unit groups", 2*r-(2*r-G-1), G+1)
same("final ordering", (j+1)*(r-j), 2*r-2+(j-1)*(r-2-j))
same("translation", X+1-(k-t), X-k+t+1)
same("remaining depth range", (k+U)-(k-h+1), h+U-1)
same("partition cost", X-g*(r+1)+g*(t+1), X-g*(r-t))
same("gain in maximum mass", r*(t+3)+g*(r-t-1)-(r*(t+2)+g*(r-t)), r-g)
print(f"Verified {len(checks)} symbolic checks for note 28.")
