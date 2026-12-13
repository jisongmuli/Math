"""Exact arithmetic for linear-250.md; fractional bounds, no enumeration of trees."""
from fractions import Fraction as F
from math import floor
def d(t):return F(str(t))
def ds(*ts):return tuple(map(d,ts))
D=400000
h=F(1,D)
assert 268*597000<160000000 and 400*D==160000000
for upper,lo,t0 in [(563,597000,d('.000101')),(841,D,d('.000150'))]:
    assert upper*lo<2**29
    assert F(60,lo)<=t0
rows=[
# q M P xi U c B a lo hi g beta C G
 (14.02,2.354,4.507,.8877,2.525,31.14,.274,1.625,.15,1,.12457,.15,16.09,2.526),
 (14.18,2.358,4.514,.8864,2.650,31.80,.260,1.600,0,.15,.12721,0,16,2.651),
 (14.38,2.363,4.522,.8848,2.823,32.60,.270,1.500,-.15,0,.13041,-.1301,15.91,2.824),
 (15.55,2.390,4.571,.8755,3.246,35.60,.240,1,-1.15,-.15,.14241,-.1421,15.86,3.247),
]
assert F(250,1)/(250-d('15.55')-h)+F(1,160000000)<d('1.07')
for i,row in enumerate(rows):
    q,M,P,xi,U,c,B,a,lo,hi,g,beta,C,G=ds(*row)
    assert B*D-1>=10000 and U>4*B and B*3+2*h<1
    assert 250-2*q-2*h>xi*(250+h)
    assert 2*(250+h)/(250-q-h)<d(2.14)
    assert P*xi>4 and 2*q+2*h+d(2.69)<34
    CQ=2*q+d('.001')
    assert beta<=max(lo,-CQ/(250-CQ))
    assert not beta<0 or c>CQ*(1-beta)
    assert c/250+2*h<g
    if not i:
        assert 20*g/7+3*h<d('1.3')*(B-h)
    else:
        assert hi<13*c/268/7
        assert hi+g<[0,d('1.07'),d('.50'),0][i]*(B-h)
    if i<3:assert 2+2*g+B+max(0,B-lo-g)<U
    else:assert 2+2*g+4*B<U
    assert U+h<G
    for b,ga in [(d(.000101),g),(d(.000150),c/268+2*h)]:
        xx=0
        for j in range(16):
            z=1-a*B-(j+1)*B/16-d(.000036)+ga
            assert z>ga and 1-z-xi*j*B/16>0
            theta=xi*(B/16-b-d(.000003))/(1-xi*(j*B/16-d(.000003)))
            assert 0<theta<1
            xx=(1-theta)*xx+theta*z-b
        print("exchange",i+1,float(ga),float(xx),float(xx-ga))
        assert xx>ga+(ds(.000092,.000107,.003550,.016000)[i] if b==d('.000101') else d(.00544))
    for blue in ([False,True] if not i else [False]):
        B1=0 if blue else B
        g1=0 if blue else g
        G1=d(2.65) if blue else G
        C1=d(15.67) if blue else C
        if blue:
            assert 2+4*g<U and U+h+g<G1
        top=1 if blue else min(hi,13*g/7+3*h)
        assert 3*(P+h+B1+g1)+d(2.14)+top+6*h-1<C1
        Jlo=q-P-B1-h
        Jhi=q-P-B1+2*h
        elo=2*M+P+B1-h-top-g1
        ehi=2*M+P+B1+3*h-(lo if blue else max(-1,lo+c/268))
        assert 2*B1<U and U+h<elo and ehi<Jlo and Jhi<11
        assert Jlo>9 and ehi<Jlo-d(.016)
        assert 2*(U-B1)-h>d(.681) and U+Jlo-2*B1-h>d(8.721)
        def price(x,r,n):return (1-x)*CQ+(C1+x+4*n)*(x+r)
        tight=[price(x,g,G1) for x in [beta,1]]
        slack=[price(x,d(.340003),11) for x in [beta,1]]
        print("blue" if blue else "red",i+1,"J-e",float(Jlo-ehi),"tight",*[float(t) for t in tight],"slack",float(max(slack)))
        assert max(tight)<c and max(slack)<82
    s=q+2*M+3*h
    gap=F(1,2)-s/250-(1+h/250)/M
    assert 7*s<250 and gap>d('.00026')
    print("mod",float(gap))
print("PASS")

