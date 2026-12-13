"""Exact arithmetic for redteam-long300.md."""
from fractions import Fraction as Q

a, e, f, D = map(Q, ('.1855', '.0003', '.39', '.0512'))
q, u, eps = Q('2.0005') * e, Q('2.18') * e, Q('1e-8')
t = (2 * Q('.0098') - Q(1, 74)) * (1 - e) - 2 * eps
assert t > 0 and 4 * (u + eps) < D**2
assert Q('1.93') * D < 1 - D/2 and Q('1.11804') * D < a
assert Q('2.41') * D < 2 * a
R = [(0, Q('2.45'))] + [
    (2 * ((1 + 2*m) * a - 1) / (m*(m+1)),
     2 * (Q('2.45')*m + Q('1.225')) / (m*(m+1))) for m in range(1, 8)]
assert 8 * R[5][0] > 2 * a + Q('2.45') * D
assert min(a-A-B*D for A, B in R) >= Q('.06006')
assert q / Q('.06006') < Q('.010')
r, x = Q('.976'), Q('.010') + 2*eps
assert (1 - (1-q)*r*r) / (1-r) < 2
d = (r-a)*(1-q-2*x)
h = (u/Q('.35') + Q('3.65')*q + a*(1-d)) / (Q('1.65')-2*a)
G = {j:d-(14+3*a)*x-2*j*h for j in range(2, 6)}
H = 1 / (Q(3, 25)/G[5] + sum(
    (Q(1, (j-1)**2)-Q(1, j**2))/G[j] for j in G))
assert G[5] > Q('.2694') and H > Q('.3915')
print('d,h,G5,H', *map(float,(d,h,G[5],H)))
for m, (A, B) in enumerate(R):
    w = min(D, 2*t*B/f)
    gap = (a-A-B*w)*t + f*(w*w/4-eps) - q
    assert gap > Q('.0000057')
    print(m, float(w), float(gap))
print('PASS')
