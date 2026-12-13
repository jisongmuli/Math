"""Rational endpoint checks for sparse-rewarm250.md."""
from fractions import Fraction as F
q=F('2.0005')*F('.000250');u=F('2.30')*F('.000250')
assert q<F('.018')*F('.0278') and F('.018')>23*u
assert (1-(1-q)*F('.976')**2)/F('.024')<2
for b,J in [(F(2),F(23)),(F('.4'),F('17.5'))]:
    for t in [F(0),F('.0278')]:
        x=t+F(2,160_000_000)
        d=F('.911')*(1-q-2*x)
        h=(u/F('.35')+F('3.65')*q+F('.065')*(1-d))/F('1.52')
        g=lambda j:d-(14+3*b)*x-2*j*h
        assert g(16)>0
        H=1/(F(3,256)/g(16)+sum((F(1,(j-1)**2)-F(1,j*j))/g(j) for j in range(2,17)))
        print(float(b),float(t),float(g(16)),float(H))
        assert H>F('.870')-J*t
print('PASS')
