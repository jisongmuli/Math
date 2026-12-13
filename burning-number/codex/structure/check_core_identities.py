"""Exact algebraic checks for notes 04 and 05. Requires SymPy.

These identities check selected counting and rounding margins. They do not
verify the geometric arguments or search over trees, orders or label sets.
"""

from sympy import Rational, cancel, symbols


R, d, p, q, a, Z = symbols("R d p q a Z")
L = R + d
N = L + 1
X = R - 13*d
Y = R - 10*d - 34


def identity(name, left, right):
    diff = cancel(left - right)
    if diff != 0:
        raise ArithmeticError(f"{name}: difference {diff}")
    print(f"OK  {name}")


# Under (1), d >= 1 and X, Y >= 0. The stage number a >= 1.
identity("tour rounding", (R-3) - 10*(d+3), Y+1)
identity("shift after extraction", (8*a+3)-(a+2)-1-(4*a+2), 3*a-2)
identity("core recovery", R-8-2*R/5-2*d, 3*Y/5+4*d+Rational(62, 5))
identity("total slack (4)", q*N-(R+q)*(R+1)+R**2+2*R-L, (q-1)*d)
identity("two packings (5a)", 9*(R-6*d-3)-4*N, 4*X+Y+4*d+3)
identity("saturated arcs (6)", 2*L-((4-8/L)*(L+3)/2-2), 12/L)
identity("opposite centers",
         (2-4/L)*((p-1)*R+d)-(R+p)-(p+1)*L+3*Z/2,
         (p-4)*R-(p-1)*d-p-4*((p-1)*R+d)/L+3*Z/2)
identity("large p margin",
         (p-4)*R-(p-1)*d-p-4*(p-1),
         (p-5)*(R-d-5)+Y+6*d+13)
identity("three pieces at one root", 2*N-3*(R+1)+3*R/2-5*d,
         X/2+Rational(7, 2)*d-1)
identity("p=4 contradiction", 3*(R+4-10*d)/2-3*d-16, X+Y/2+7)
identity("two complements (8b)", 6*d+2-(16*d+8)/3, 2*(d-1)/3)
identity("last count (9)", R+3-L/2-6*d-2, X/2+1)
identity("square example", 1+L+(3*R/4)*(4*R/3)+R-d, (R+1)**2)
identity("core difference", (3*R/4)*(R/3), R**2/4)
