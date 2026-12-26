"""Check integer implications in notes 45-48. Requires z3-solver.

The tree geometry, selection arguments and the interval charging proof
are not formalized here.
"""
from z3 import And, If, Ints, Not, Or, Solver, sat, unsat

k, m, a, b, e, f, g, h, j, p, q, r, t, u, v, x, y, z, H, N = Ints(
    "k m a b e f g h j p q r t u v x y z H N")
done = []


def check(label, assumptions, *claims):
    solver = Solver()
    solver.set(timeout=10000)
    solver.add(*assumptions)
    assert solver.check() == sat, (label, "empty or unknown hypotheses")
    solver.add(Not(And(*claims)))
    result = solver.check()
    if result != unsat:
        raise AssertionError((label, result, solver.model() if result == sat else None))
    done.append(label)


# Note 45.
check("shift count", [a >= 0, m >= 1], 2*a+8*m+1 > 2*a+4*m+4*m)
check("left and right buffers", [m >= 1, a >= 0, 0 <= b, b <= a+2*m],
      b+2*a+8*m < 4*a+12*m)
check("meeting at both ends", [a >= 0, m >= 1, e >= 2*a+4*m,
      x >= 0, x <= e], Or(x >= a+2*m, e-x >= a+2*m))
check("stub diameter", [k >= 2, k % 2 == 0, 2*j < k, j > 0,
      g+2*b <= k, p >= 2*j], g-p+2*b <= 2*(k/2-j))
big = [k >= 10000, k % 2 == 0]
cmax = 50*(2*k-50)
L = cmax-2*((27*k+31)/32)
check("track length", big, L > 43*(2*k-2), L+1 <= 100*k-1)
track = big+[m >= 43, 32*m <= k, 0 <= a, a <= f, f <= 10*m]
check("track intervals", track, L >= 2*a+4*m,
      4*a+12*m < 2*((13*k+15)/16)+1, (13*k+15)/16 <= k-50)
check("width tuning", track, f+44*m-484 <= cmax-L,
      cmax-L <= 12*(k-50-(13*k+15)/16))
check("reserve after rounding", track, f+44*m-485 >= 3*a+12*m)
check("low price", [m >= 43], 22*22+(m-22)*44 == 44*m-484)
check("true deletion", track+[g <= L+f+44*m-484],
      g+m*k-(44*m-484) <= L+f+m*k)

# Note 46.
check("lowest violation", [m >= 1, a >= 0, b >= 0, a+b >= 1,
      e >= 10*m-1, e <= 1+10*(m-a)-2*b],
      a == 0, b == 1, e == 10*m-1)
check("one main", big+[m >= 1, 10*m <= k, e == 10*m-1],
      e-1 <= k-2, e-2*m+2+2*(m-1)-1 == e-1)
fringe = [m >= 1, g >= 8*m+2, e == 10*m-3-g, e >= 0]
check("near end", fringe+[0 <= b, b <= e, t >= 0, g-t+b >= 8*m+2],
      m >= 3, 2*t < g, t+b <= 2*m-5-e+2*b)
check("side paths", fringe+[x+y <= e, a <= 2*m-5-e+2*x, b <= 2*m-5-e+2*y],
      a+b <= 4*m-10, 10*m-4-(a+b+2*(2*m-5)) >= 2*m+16)
check("bad interval", fringe+[0 <= b, b <= e, x+y == 10*m-4,
      t+b > x, g-t+b > y], x >= t+e-b, x <= t+b-1, 2*b > e)
check("avoid equality", fringe, (2*m+16)/2 > (e+1)/2+1)
check("global count", big+[u >= 0, b >= 1, b <= u+10],
      10*k+b-1+(30+2*b)*(100*k-1) <= (5200+200*u)*k)

# Note 47.
arm = [m >= 1, k >= 13*m]
check("available radii", arm, 2*(11*m-1)+1 == 22*m-1, k-11*m >= 2*m)
check("deficit", arm+[22*m-1 <= g, g <= 2*k-1, j > 0, j <= m,
      r == (g-1)/2-j+1], r >= 10*m, g-2*r-1 <= 2*j-1)
check("endpoint pair", arm+[0 <= t, t <= 4*m, x == 3*m-1+t, y == 10*m-1-x],
      x >= 3*m-1, y >= 3*m-1, x != y, 2*x >= 6*m-3, 2*y >= 6*m-3)
check("separated seams", arm, 8*m+4*m < 20*m, 2*(20*m+1) > 28*m)
check("forbidden shifts", arm, 4*m+1 > 2*m+2*m)

# Note 48. Use integer-scaled inequalities to keep large products exact.
check("batch size", [H >= 1, p >= 33*H, b >= 4, p > 10*H*(b-1), p <= 10*H*b],
      p-5*H*b >= 13*H)
check("row spread", [H >= 1, g <= 9*H+H], 26*H+1 >= 2*g+6*H)
long = [m >= 1, h >= 0, k >= 128*h+2048*m]
check("two heights", long, 128*(h+2*m) <= k, 2048*(h+100*m) <= 100*k)
check("small core bound", [k >= 2048],
      7*(2209*(16*k)**2+100*k*k) <= (2048*k)**2)
check("long reservoir", long, 6*k*k > 7*m*(2*k+100*m))
check("singleton payment", long+[1 <= N, N <= 2*k-1,
      p == If(k/4 >= N/2, k/4, N/2)], p < k, 0 <= 2*p+1-N, 2*p+1-N < 2*k)
multi = long+[N >= 2*k, 7*(N-1) <= k*k, p >= 1, (p-1)*3*k < N, N <= p*3*k]
check("number of pairs", multi, 20*p <= k, 4*N >= 6*k*p, N <= 3*k*p)
check("pair gap", long+[g == k/10, H == h+100*m],
      g >= 2*H, 2*(k/4)+1 >= 2*(g+1)+6*H)
check("shifted template", long+[1 <= p, 20*p <= k, g == k/10],
      g > p, 3*k-4-4*(g+p+1) >= 8*(k/4), 6*k-4+4*(g+p+1) <= 8*(k-1))
check("residual longest", long, (k/4)*(k/4) > m*(2*k+100*m))
check("forest cut", [p >= 1, a >= 12*p], a*a >= p*(100*p+2*a))
check("even targets", [p >= 1, 10*p <= a, a < 12*p],
      100*p-a-p > 6*a)
check("odd pair choices", [p >= 2, 10*p <= a], 2*(p+4*(p-2))+2 < a)

print(f"Notes 45-48: {len(done)} unbounded integer checks passed.")
