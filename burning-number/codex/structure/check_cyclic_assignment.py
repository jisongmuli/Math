"""Symbolic checks for notes 30-32 and direct checks of fixed certificates.

No search over tree orders, row tables, permutations or values of k.
"""
from sympy import symbols, expand
from cyclic_assignment import assign

K, s, A, D, n, h, m, r, M = symbols("K s A D n h m r M")
u, v, d, x, y, z, B, w, t = symbols("u v d x y z B w t")
R, eta, L, X, P, Q, a, c, J = symbols("R eta L X P Q a c J")
checks = []


def same(name, lhs, rhs):
    diff = expand(lhs - rhs)
    if diff != 0:
        raise AssertionError((name, diff))
    checks.append(name)


# 30: moving a chain, rotation, and total delay.
C = u + v - d
same("initial difference", u - (C-v), d)
same("old label after shift", y - (C-z), z - (C-y))
same("winding length", y + n*w - x, n*w + y - x)
same("level threshold", K - 1 - v + x - t, K - t - (v-x+1))
same("one long row at end", (K-1)*(s-1) - (K-1), (K-1)*(s-2))
same("shortened time", x + A - (h-1) - (K-h), x + A - (K-1))
same("tail delay", h-1 + (h-1)*(s-2), (h-1)*(s-1))
same("front delay", (K-1)*(s-1) - (h-1)*(s-1) - (K-h)*(h-1), (K-h)*(s-h))
cost = 2*K*(K-1) - 2*A + 2*K*s - D
same("budget", cost-2*K**2, 2*(K*(s-1)-A)-D)
same("rounding", K*(s-1)-(2*s-1)/2, ((K-1)*(s-1)*2-1)/2)
same("two maximal rows over budget", 2*(4*K-3)+2*(K-2)**2-2*K**2, 2)
same("delayed pair budget", 3*m*(3*m+3*m), 2*(3*m)**2)
same("delayed pair gap", (3*m-1)**2-3*m*(2*m-1), 3*m*(m-1)+1)
same("tail before last wrap", n-(L-u)+s+(L-s), n+u)
same("tail after last wrap", n+s+(u-s), n+u)

# 31: geometric lengths, all low levels, and square-order family.
same("path obstruction", r**2-M-(r-M+1)*(r-1), 1+M*(r-2))
same("four terminals", a+c+J, ((a+c+2*J)+(a+c))/2)
same("four terminal lower bound", ((4*X+2)+(4*y+2))/2, 2*X+2*y+2)
same("large height", L + (2*X-P)-2*X, L-P)
same("small height", L+X-2*X, L-X)
same("zero radius margin", 2*(Q-X-1)-(2*Q-(2*X+1)-1), 0)
same("equal height correction", 2*(Q+eta-X-eta)-(2*Q-2*X-1), 1)
sigma = R+eta-h
same("low threshold", R-(h-t)+eta, t+sigma)
same("row budget", h*(h-1)-v-(h-1)*(s-sigma-1), (h-1)*(R+eta+1)-v-(h-1)*s)
N = m*(3*K+4*R+6*m-2)
same("even order", N.subs({K: 6*m, R: 3*m}), (6*m)**2-2*m)
same("odd order", N.subs({K: 6*m+1, R: 3*m+1}), (6*m+1)**2-7*m-1)
same("row total", 2*m*(3*m-1)+m*(m-1)+2*m**2, 3*m*(3*m-1))
same("uniform excess", m*(12*m-3)+8*m**2-2*(3*m)**2, m*(2*m-3))


# 32: costs, timing and a square-order family with nonconstant maxima.
q = symbols("q")
H = 12*q
total = 4*q*10*q + 8*q*q
same("last trigger", x + (K-1-v) - (K-1), x-v)
same("clipped interval", t + L - (K-1-v), (t-(K-1)) + v + L)
same("column increment", (D-d) - (t-d), D-t)
same("equal maxima", K*v + K*(K-v+sigma), K*(K+sigma))
same("two row values", total, H*4*q)
same("row costs", 4*q*(H+3*10*q)+8*q*(H+3*q), 2*H**2)
same("order", 4*q*3*(H+10*q)+8*q*3*(H+q), (2*H)**2)
same("main criterion gap", (H-1)**2-H*(H-1-4*q), H*(4*q-1)+1)
same("constant cap gap", total-H*(H-10*q), 24*q**2)
same("cap rounded down", 4*q*(2*q-1)+8*q*(5*q+1)-4*q*H, 4*q)
same("early margin", 4*q-((5*q+1)-(2*q-1)), q-2)


def verify(rows, R, eta):
    solution = assign(rows, R, eta)
    if sorted(high for high, _ in solution) != list(range(R, R+len(rows))):
        raise AssertionError("High labels")
    used = set()
    for row, (high, lows) in zip(rows, solution, strict=True):
        for value, low in zip(row, lows, strict=True):
            need = R + value - high
            if need <= 0:
                assert low is None
            else:
                assert low is not None and need-eta <= low < R and low not in used
                used.add(low)
    return used


# The displayed example, one tied-height group using zero, and a long row.
verify([[7, 9]]*4 + [[5]]*2 + [[6]]*4, 10, 0)
assert 0 in verify([[2, 2], [2], [2]], 2, 1)
verify([[5, 5, 5], [1, 5], [2], [1], [5], []], 6, 0)
# Section 5 of note 32, at its boundary q=2.
verify([[20, 20]]*8 + [[2, 2]]*16, 24, 0)
print(f"Notes 30-32: {len(checks)} symbolic identities and 4 fixed certificates OK.")
