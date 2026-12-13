"""Rational endpoint certificate for sparse-rewarm.md (no numerical quadrature)."""
from fractions import Fraction as F
L = 300_000_000
e = F('.000180')
a = F('.070')
u = F('2.082')*e
q = F('2.0005')*e
r = F('.98')
assert (1-(1-q)*r*r)/(1-r) < 2
assert q < F('.018')*F('.0201') and F('.018') > 25*u
for t in (F(0),F('.0201')):
    x = t+F(2,L)
    d = (r-a)*(1-q-4*x)
    h = (u/F('.35')+F('3.65')*q+a*(1-d))/(F('1.65')-2*a)
    b = d-20*x
    G = {j:b-2*j*h for j in range(2,17)}
    assert G[16]>0
    W = F(3,256)/G[16] + sum((F(1,(j-1)**2)-F(1,j*j))/G[j] for j in range(2,17))
    H = 1/W
    assert H > F('.87')-25*t
    print('t, d, h, G16, H:',*(f'{float(z):.12f}' for z in (t,d,h,G[16],H)))
t0 = (1-e)/149-F(2,L)
assert F('.87')-25*t0>F('.702')
print('PASS')
