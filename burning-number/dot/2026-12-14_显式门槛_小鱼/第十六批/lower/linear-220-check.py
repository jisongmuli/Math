"""220D rational endpoint checks.  D>400000; all lower-case ratios use D."""
from fractions import Fraction as F

def d(t): return F(str(t))
def ds(*ts): return tuple(map(d,ts))

D=400000
K=220
h=F(1,D)
omega=d(.000095)
assert 250*D==100000000 and 526*D<3**18 and 38*h<=omega
q,M,U,xi,P,CQ,c,g=ds(13.58,2.433,2.737,.8719,4.588,28.161,32.32,.14692)
beta=d(-.1468)
xi0=d(.8674)
assert K-2*q-2-2*h>xi0*K
T=d(2.15)
assert 2*q+1+4*h<CQ and K-CQ>xi*K
assert 2*K/(K-q-1-2*h)<T
assert 2*q+4*h+d(2.81)<35 and K-1-d(2.81)*3-35>35
assert -CQ/(K-CQ)>beta and beta+c/K>0
assert 4/xi+h<P and c/K+2*h<g
assert 20*g/7+3*h<d(.421) and 13*g/7+3*h<d(.274)
assert d(1.2)*(d(.294)-h)>d(.3527)
assert 2+2*g+d(.368)<U and 2+g+d(.588)<U and U>4*d(.368)
assert 2+4*g<U and U+h+g<d(2.885)
assert d(2.81)>2*(1+d(.4)+h)
assert 43*h<d(.000110) and h<d(.000003)
for low in (True,False):
    if low:
        B=d(.294)
        assert 16*B/65<d(.073)
        assert 2*B/3-2*h/3>g
        assert 2*B/3+(d(.073)*13/6)+d(73)/6*h<d(.36)
        rows=[(4*B/3+23*r/6,r) for r in ds(0,.073)]
        tmax=d(.073)
    else:
        B=d(.22)
        rows=[]
        for A in ds(.3527,.421):
            r=A/4-d(.001)
            assert 0<r-h and r<d(.49)*(B-h)
            assert A>=max(4*r+4*h,2*B/3+13*r/6+4*h)
            assert A-g>2*r and B+r<d(.368)
            rows.append((B+r+A,r))
        tmax=d(.105)
    assert B*D-1>=10000 and 3*B+2*h<1 and tmax<c/K
    assert B+tmax<d(.368)
    for Delta,t in rows:
        xx=0
        for i in range(1,17):
            z=1-Delta-i*B/16+g-d(.000110)
            assert z>g and 1-z-xi0*(i-1)*B/16>0
            theta=xi0*(B/16-omega-d(.000003) )/(1-xi0*((i-1)*B/16-d(.000003)))
            assert 0<theta<1
            xx=(1-theta)*xx+theta*z-omega
        print('exchange B, t, margin:',float(B),float(t),float(xx-g+t-h))
        assert xx-g+t-h>(d(.000079) if low else d(.007))
    margin=q+1-2*P-2*M-4*h-2*B+c/K-tmax
    print('J-e',float(margin))
    assert margin>d(.023)
assert q+1-2*P-2*M-4*h>d(.53)
C=d(14.37)
assert 3*(P+h+d(.294)+g)+d(.274)+6*h-1<C
assert 3*(P+h)+6*h<C
assert P-T/2-1+beta>0
Jlo=q-P-h-d(.294)
Jhi=q+1+h-P+T/2
elo=2*M+P-T/2-1-g
assert Jlo>d(8.69) and Jhi<d(11.1) and U+h<elo
assert 2*(U-d(.294))-h>d(.801) and U+Jlo-2*d(.294)-h>d(9.201)
for num,r,cap in [(d(2.885),g,d(32.31)), (d(11.1),d(.400003),d(83.68))]:
    vals=[(1-x)*CQ+(C+x+4*num)*(x+r) for x in (beta,1)]
    print('tight/loose', *map(float,vals))
    assert max(vals)<cap
assert d(32.31)<c and d(83.68)<K*d(.4)
s=q+1+2*M+3*h
gap=F(1,2)-s/K-(1+h/K)/M
print('mod margin',float(gap))
assert 7*s<K and gap>d(.00059)
print('PASS')
