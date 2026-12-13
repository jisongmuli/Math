from fractions import Fraction as F
def d(t):return F(str(t))
def ds(*ts):return tuple(map(d,ts))
rows=[[14.12,2.385,4.548,0.8797,2.562,31.86,0.19,0.085,1,0.13559,0.085,16.04,2.563],
[14.39,2.392,4.56,0.8774,2.75,32.61,0.308,0.01,0.085,0.13878,0.01,16.26,2.751],
[14.46,2.394,4.563,0.8768,2.78,32.95,0.29,-0.055,0.01,0.14023,-0.055,16.15,2.781],
[14.56,2.397,4.568,0.876,2.87,33.35,0.28,-0.16,-0.055,0.14193,-0.1416,16.09,2.871],
[15.75,2.427,4.621,0.8658,3.36,36.53,0.26,-1.16,-0.16,0.15546,-0.155,16.13,3.361]]
D=400000
K=235
h=F(1,D)
omega=d(.000095)
assert 250*D==100000000 and 526*D<3**18 and F(38,D)<=omega
assert F(K,1)/(K-d('15.75')-h)+F(1,100000000)<d('1.08')
for i,row in enumerate(rows):
    q,M,P,xi,U,c,B,lo,hi,g,beta,C,G=ds(*row)
    print("row",i+1)
    assert B*D-1>=10000 and U>4*B and B*3+2*h<1
    assert K-2*q-2*h>xi*(K+h)
    assert 2*(K+h)/(K-q-h)<d(2.15)
    assert P*xi>4 and 2*q+2*h+d(2.81)<35
    CQ=2*q+d('.001')
    assert beta<=max(lo,-CQ/(K-CQ))
    assert not beta<0 or c>CQ*(1-beta)
    assert c/K+2*h<g
    top=min(hi,13*g/7+3*h)
    Am=top+g
    AL=lo+c/K
    if not i:
        assert Am<d('.388')
        assert AL>d('.22057')
        for L in [d('.22057'),d('.388')]:
            for du in [L/4-d('.012')-h,L/4-d('.012')]:
                assert 0<du<min(g,d('.086'),d('.49')*(B-h))
                assert L>max(4*du+4*h,2*B/3+13*du/6+4*h)
                assert U>2+2*g+B+du+max(0,B+du-L)
    else:
        assert hi<13*c/K/7
        assert Am<([0,d('.73'),d('.73'),d('.4'),0][i])*(B-h)
        if i<4:assert 2+2*g+B+max(0,B-lo-g)<U
        else:assert 2+2*g+4*B<U
    assert U+h<G
    assert B*3+h <1-h
    assert d('2.81')>2*(1+d('.4')+h)
    assert K-1-d('2.81')*3-35>35
    for L in ([d('.22057'),d('.388')] if not i else [0]):
        du=L/4-d('.012') if not i else F(0)
        zoff=[B+du+L,7*B/5,7*B/5,7*B/5,B][i]
        xx=0
        for j in range(16):
            z=1-zoff-(j+1)*B/16-d(.000036)+g
            assert z>g and 1-z-xi*j*B/16>0
            theta=xi*(B/16-omega-d(.000003))/(1-xi*(j*B/16-d(.000003)))
            assert 0<theta<1
            xx=(1-theta)*xx+theta*z-omega
        assert xx-g+du-h > ds(.00156,.00194,.00170,.00028,.01030)[i]
        print("exchange",float(xx),float(xx-g+du-h))
    for blue in ([False,True] if not i else [False]):
        B1=0 if blue else B
        g1=0 if blue else g
        G1=d(2.699) if blue else G
        C1=d(15.8) if blue else C
        if blue:
            assert 2+4*g<U and U+h+g<G1
        top=1 if blue else min(hi,13*g/7+3*h)
        print("C",float(3*(P+h+B1+g1)+d(2.15)+top+6*h-1),float(C1))
        assert 3*(P+h+B1+g1)+d(2.15)+top+6*h-1<C1
        Jlo=q-P-B1-h
        Jhi=q-P-B1+2*h
        elo=2*M+P+B1-h-top-g1
        ehi=2*M+P+B1+3*h-(lo if blue else max(-1,lo+c/K-(d('.086') if i==0 else 0)))
        assert P-1+beta>0
        assert 2*B1<U and U+h<elo and ehi<Jlo and Jhi<11
        assert Jlo>9 and Jlo-ehi>d('.008')
        assert 2*(U-B1)-h>d(.801) and U+Jlo-2*B1-h>d(9.201)
        def price(x,r,n):return (1-x)*CQ+(C1+x+4*n)*(x+r)
        tight=[price(x,g,G1) for x in [beta,1]]
        slack=[price(x,d(.400003),11) for x in [beta,1]]
        print("blue" if blue else "red",i+1,"J-e",float(Jlo-ehi),"tight",*[float(t) for t in tight],"slack",float(max(slack)))
        assert max(tight)<c and max(slack)<87
    s=q+2*M+3*h
    gap=F(1,2)-s/K-(1+h/K)/M
    assert 7*s<K and gap>d('.00029')
    print("mod",float(gap))
print("PASS")
