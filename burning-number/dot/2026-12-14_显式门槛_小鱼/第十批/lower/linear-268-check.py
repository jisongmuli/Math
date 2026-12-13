"""Exact rational checks for linear-268.md."""
from fractions import Fraction as F
def d(x):return F(str(x))
def ds(*args):return tuple(map(d,args))
D0=1400000
h=F(1,D0)
m0=4*10**8
assert m0>280*D0 and 1401*D0<F(3,2)**53 and F(112,D0)<d('.000081')
for j,vals in enumerate([
[14.18,2.332,4.474,2.782,32.8,.8941,.264,.12240,-.11836,28.361,3.047,9.441,9.416,31.831,32.694,.000870],
[15.24,2.353,4.516,3.12,34.65,.8862,.213,.12930,-.12834,30.481,3.334,10.510,10.436,34.421,34.191,.000585]
]):
    q,M,P,U,c,x,B,g,beta,C,G,Jmin,Emax,v0,v1,gap=ds(*vals)
    assert c/268+2*h<g
    assert 1-(2*q+3*h)/268>x and 2*q+3*h<C
    assert 2/(1-(q+2*h)/268)<d('2.13')
    assert 2*(q+h)+d('2.63')<d('33.12')
    assert 268-2*(q+h)-3*d('2.63')>d('33.12')
    assert -C/(268-C)>beta and C/(1-C/268)<[d(31.718),d(34.393)][j]<c
    if j==0:
        assert g*20/7+3*h<d('.350')<4*(B-h)/3-2*h
        assert B==16*d('.0165')
        assert 1-F(5,3)*B-14*h>=d('.55999')
        assert d('.0165')-h-d('.000081')>d('.016417')
        X=F(0)
        for i in range(1,17):
            z=d('.55999')-d('.0165')*i+g
            r=x*d('.016417')/(1-x*(d('.0165')*(i-1)-d('.000001')))
            assert 1-z-x*d('.0165')*(i-1)>0 and z>g and 0<r<1
            X=(1-r)*X+r*z-d('.000081')
            if i%4==0:
                assert X>ds(.03729,.07050,.09934,.12350)[i//4-1]
        assert X>g
    else:
        assert g<d('.130') and 1-2*B-3*h>d('.57399')
        X=(B-d('.000082'))*x*(d('.57399')+g)-d('.000081')
        assert X>d('.13262')>g
    assert 4/x<P
    assert q-P-h-B>Jmin>Emax>2*(M+h)+P+h+B+[d('.130')-c/280,F(1)][j]
    assert q+h-P-(B-h)*j<d('10.52') and 4*B<U and U+h<2*M+P-1-g
    assert 3*(P+h+B+g)+d('2.13')+[g*13/7+3*h,-d('.130')][j]+6*h-1<ds(15.939,15.575)[j]
    if j==0:assert 3*(P+h)+d('2.13')+6*h<d('15.553')
    T=lambda z,G,w:(1-z)*C+(d('15.94')+z+4*G)*(z+w)
    assert T(beta,G,g)<v0<c and T(1,G,g)<v1<c and U+h+max(g,B)<G
    assert max(T(z,d('10.52'),d('.310001')) for z in (1,beta))<d('77.317')<d('.31')*268
    assert 2*(1+d('.31')+h)<d('2.63')
    if j==0:assert 2+g+2*B+d('.130')<=d('2.7804')<U
    else:assert 2+2*g+4*B<=d('3.1106')<U
    assert 2*(d('.31')+h)+h<d('.621')<2*(U-B)-h
    assert 6+8*(d('.31')+h)+h<d('8.481')<U+Jmin-2*B-h
    s=q+2*M+3*h
    assert 7*s<268 and F(1,2)-s/268-(1+F(1,m0))/M>gap
    print(j+1,*[float(v) for v in [X,T(beta,G,g),T(1,G,g),T(1,d('10.52'),d('.310001')),F(1,2)-s/268-(1+F(1,m0))/M]])
print('PASS')
