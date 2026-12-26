"""Unbounded integer checks for notes 40 and 41. Requires z3-solver.

Checks the local radius inequalities and the numerical invariants of the
schedule. The cut moves and the combinatorial proof are in the paper.
"""
from z3 import And, If, Ints, Not, Or, Solver, sat, unsat

k, K, u, v, x, y, D, T, a, b, r, t, f = Ints("k K u v x y D T a b r t f")
checks = []
base = [K >= 1, 2*K <= k, k <= 2*K+1]


def check(label, assumptions, *claims):
    s = Solver()
    s.add(*base, *assumptions)
    if s.check() != sat:
        raise AssertionError((label, "empty hypotheses"))
    s.add(Not(And(*claims)))
    result = s.check()
    if result != unsat:
        raise AssertionError((label, result, s.model() if result == sat else None))
    checks.append(label)


def minimum(a, b):
    return If(a < b, a, b)


def maximum(a, b):
    return If(a > b, a, b)


def cost(T, low, deficit):
    return minimum(maximum(T+1, deficit-T),
                   maximum(T-low+1, low+deficit-T))


def pair(label, assumptions, near, far, other_near, other_far, first, second):
    """Widths on the two paths. 'near' supplies the coverage across the edge."""
    e = near+far-first
    missing = second-other_near-other_far
    radius = (near-1)/2
    center = minimum(radius, maximum(radius-e, D))
    need = cost(T, other_near, missing)
    widths = [near, far, other_near, other_far]
    check(label, assumptions, D >= 0, 2*D < first, T >= 0, 2*T < second,
          e >= 0, missing >= 1, center >= 0, center < first,
          center <= radius, center+radius+1 >= first-far,
          *[And(z >= 1, z%2 == 1, z <= 2*k-1) for z in widths],
          need <= D+e, 2*need <= near-1, need <= near-1-D,
          center-D <= radius-need, D-center <= radius-need)


check("gap upper bound", [T >= 0, u >= 1, f >= 1],
      cost(T, u, f) <= maximum(f, maximum((u+f+1)/2, T-u+1)))

odd = [u >= 1, u%2 == 1, v >= u+2, v%2 == 1, v <= 2*K-1]
bridge = odd+[u+v == 2*K, b >= 1, 3*b <= K, u <= 2*b-1,
              2*b+1 <= r, r <= 2*K-2*b-1, 0 <= T, T <= k-1, 1 <= f, f <= 2]
check("shared endpoint and later deficit", bridge,
      2*k-1-u-v >= v, v >= 2*K-2*b+1, cost(T, r, f) <= v,
      r+2 <= 2*K-1, u+v+(2*k-u)+(2*k-v) == 4*k)

straight = odd+[u+v == 2*K, 0 <= x, x <= k, 0 <= y, y <= k-1, x+y >= 1]
reverse = Or(y >= x+1, And(x == k, y == k-1))
pair("flat to long", straight+[reverse, D == y, T == x],
     2*k-u, u, v, 2*k-v, 2*k, 2*k+1)
pair("long to flat", straight+[Not(reverse), D == x, T == y],
     2*k-u, v, u, 2*k-v, 2*k+1, 2*k)

neg = odd+[0 <= D, D <= k-1, 0 <= T, T <= k-1]
early = neg+[v >= u+4, v <= k-3, 2*u+v <= 2*k-4, D >= T, T <= k-3,
             0 <= a, a <= 1, 0 <= b, b <= 1, a+b >= 1, D+T >= 2-a-b]
pair("negative early swap", early, 2*k-u-2, v, u, 2*k-v, 2*k-a, 2*k-b)
late = neg+[v <= k-3, D >= k-2, T >= k-2, 0 <= b, b <= 1]
pair("negative late swap", late, 2*k-u, u, v, 2*k-v-2, 2*k-1, 2*k-b)

pos = odd+[0 <= T, T <= D, D <= k]
pair("positive early swap", pos+[u >= 3, 2*u+2 <= k],
     2*k-u+2, v, u, 2*k-v, 2*k+1, 2*k+1)
pair("positive central", pos+[u >= 3, T >= k-1],
     2*k-u+2, u, v, 2*k-v, 2*k+1, 2*k+1)
pair("positive late swap", pos+[2*u+2 <= k, T <= k-2, v >= u+4],
     2*k-u, v, u, 2*k-v+2, 2*k+1, 2*k+1)

check("four slots", odd+[u+v == 2*K, v >= u+6],
      v-2 >= u+4, v-2 <= k-3, 2*u+v-2 <= 2*k-4,
      2*(u+2)+2 <= k, v >= u+2+4)
check("three slots negative singleton", odd+[u+v <= k, v >= u+4],
      2*u+2 <= k, (u+2)+(v-4) <= k)
check("three slots positive singleton",
      odd+[u+v <= k, v <= k-3, t >= 0, v-2*t >= u+4*t+4],
      v-2*t <= k-3, 2*(u+4*t)+(v-2*t) <= 2*k-4)
check("central negative pair", odd+[v >= u+4], u+2 <= k-3)
check("central positive pair", odd+[v >= u+6], u+4 >= 3, u+6 <= k-1)
check("central positive with single negative",
      odd+[v >= u+4], u+2 >= 3, u+4 <= k-1)
# Note 41: an unpaired positive singleton can leave the very top available.
pair("negative pair at untrimmed upper end",
     neg+[v >= u+4, 2*u+v <= 2*k-4, T <= k-3, D >= T],
     2*k-u-2, v, u, 2*k-v, 2*k-1, 2*k-1)
check("three slots after shrinking upper end",
      odd+[u+v <= k, t >= 0, v-2*t >= u+4*t+4], 2*(u+4*t)+(v-2*t) <= 2*k-4)
check("negative singleton covers a short path", odd, u+2*k-u-2 == 2*k-2)
check("exchange", odd+[v == u+2],
      u+(2*k-v) == 2*k-2, v+(2*k-u) == 2*k+2)

print(f"Notes 40-41: {len(checks)} unbounded integer checks passed.")
