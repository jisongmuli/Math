"""Exact polynomial checks for notes 19-22. Requires SymPy.

Each substitution describes a whole range. No tree, value of k, or
label assignment is enumerated. The geometric proofs are in the notes.
"""
from sympy import Poly, Rational as Q, expand, symbols

k, d, a, c, m, W, b, L, B, s, j, q, r, g, h, t, i, u, l = symbols(
    "k d a c m W b L B s j q r g h t i u l"
)
x, y, z = symbols("x y z", nonnegative=True)
checks = []


def equal(label, left, right):
    residual = expand(left-right)
    if residual != 0:
        raise AssertionError((label, residual))
    checks.append(label)


def bound(label, expr, strict=False):
    polynomial = Poly(expand(expr), x, y, z)
    if min(polynomial.coeffs()) < 0 or (strict and polynomial.TC() <= 0):
        raise AssertionError((label, polynomial.as_expr()))
    checks.append(label)


def scale(expr):
    return expr.subs(q, k/127).subs(k, 16384*d+x).subs(d, 1+y)


# 19. Real width floors and integer separation.
equal("large block", m*(W-b)-((m+1)*W-2*(W-b*(m-1))), W-(3*m-2)*b)
equal("suffix", W-b-b*j, W-b*(j+1))
equal("suffix threshold", W-b-3*(m-1)*b, W-3*m*b+2*b)
equal("spare length", s*W+h-1-s*(W-1), s+h-1)
P = W-1-2*B-2*L
equal("group diameter", 2*(W-1+2*B-(P-2*B)), 12*B+4*L)
equal("shallow scatter", P+W-1+2*B, 2*(W-1-L))
bound("common ancestor", (P-4*B-1).subs({W:32*L, B:L}).subs(L, 1+x), True)
bound("one step merge", (32*L-2-16*L).subs(L, 1+x))
bound("strict large cut", ((32-1-3)*L).subs(L, 1+x), True)
equal("first slot", 2*(2*i), 4*i)
equal("later slots", 2*(2*l-1), 4*l-2)

# 20. q is rounded up. The maximal packing is used on a local neighborhood.
bound("rounding q", scale(k/127-k/128-1))
bound("two balls even", (2*r+2-s).subs(s, 2*r), True)
bound("two balls odd", (2*r+2-s).subs(s, 2*r+1), True)
equal("three root paths", k-s-r-1+3*(r+1), k-s+2*r+2)
bound("third task inward", (13*a-(4*a+8*a-1)).subs(a, 1+x))
bound("third task outward", (13*a-(2*a-1+8*a-1)).subs(a, 1+x))
bound("third point exists", scale(k-39*d-2), True)
bound("separated sites", scale(k-51*d-2*(1+Q(1,224))*k/3-4))
bound("floor on c", (17*(2*c-1)-(10*c+7)).subs(c, 1+x))
N0 = k-39*d-2*m
equal("neighborhood cost", a*N0+(N0-12*d)*a/136+3*a*m,
      a*k*(1+Q(1,136))-a*d*(39+Q(51,136))+a*m*(1-Q(2,136)))
bound("volume contradiction", scale(k*(Q(1,136)-Q(1,224))-d*(39+Q(51,136))), True)
equal("reserve length", a-c-(a-4*c), 3*c)
equal("two ball reserve", 2*(a-4*c)-(a+2*c-2), a+2-10*c)
equal("first group difference", a-c+3*c-c, a+c)
equal("close handoff", a+12*a+4*a-12*a, 5*a)
equal("triple handoff", a+2*c+2*(4*a-c)-4*a, 5*a)
bound("next wave size", scale(k-31*d-3*(q+3*d)-3*k/4), True)
bound("next wave contradiction", Q(9,8)-1-Q(1,224), True)
bound("interleave margin", (5*a-1-3*a-1).subs(a, 1+x))
bound("number of large balls", (3*q-18*d-2*q).subs(q, 128*d+x).subs(d, 1+y))
equal("labels", (k-d)+c+a-c+h, k-d+a+h)

# 21. Charging rounded counts and the single missing ball.
bound("small components", scale(k-12*q-k/2-6*d), True)
bound("early task width", (32*a+16*l-12*a-4*l).subs({a:1+x, l:y}))
bound("early mark reach", (k-2-2*(12*a+4*l)-(k-26*a-16*l-1)).subs({a:1+x, l:y}))
bound("minimum width", scale(k-72*d-12*d), True)
bound("surcharge", scale(k/2-9*16*d), True)
C = 32*a+16*g
equal("rounded debit", Q(9,8)*C, 36*a+18*g)
equal("budget threshold", d*k-g*k/2-(d-a+1)*(k-Q(9,8)*C),
      (a-1)*k+(d-a+1)*(36*a+18*g)-g*k/2)
bound("positive selection", scale(k/2-18*d-36*d), True)
bound("volume threshold", scale(k/224-72*d))
bound("minimality", (72*(a-1)-36*a).subs(a, 2+x))
bound("last count", scale((d+1)*(k-36)-d*k), True)
bound("last rounding", scale(k/2-32*(2*d+1)-16*d), True)
bound("special width", scale(k-64-32*97*d))
equal("special order", (r-1+1)*(k-64)+64*r, r*k)
bound("other tasks keep slots", (32+4*i)-(12+4*(i+1)))
bound("chosen path length", (k-64-7)-(k-80), True)
bound("deep group", scale(k-12*q-7-224*d-3*k/4), True)
bound("one target per group", scale(2*(k-64)-1-2*(k+224*d-3*k/4)), True)
bound("short entrance prefix", scale(k/4-(112*d-80+12*q+7)), True)
equal("attachment hull", 33*d+4*(80*d+32*d), 481*d)
bound("concentrated marks", scale((k-d)/4-481*d), True)

# 22. The covering depth and the residual count.
equal("station reach", k-1-(2*(3*q-1)+1+2*q), k-8*q)
bound("fallback reach", (8*128*d-4-481*d).subs(d, 1+x))
equal("disjoint witnesses", (r-s)+(r-t)+1+s+t, 2*r+1)
R = k-8*q
equal("uncovered vertices", (d+8*q)*k-(k**2-(k-d+1)*(R+1)),
      2*k-d+1+8*q*(d-1))
equal("leaf spacing", 2*k-16*(k/128+1)+1, 15*k/8-15)
equal("leaf path remainder", k*(k/16384+8*(k/128+1)), 1025*k**2/16384+8*k)
print(f"Verified {len(checks)} symbolic checks for notes 19 through 22.")
