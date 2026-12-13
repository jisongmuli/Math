"""Exact rational checks for linear-280.md."""
from fractions import Fraction as F
def d(x):return F(str(x))
def ds(*args):return tuple(map(d,args))
D0=1250000
h=F(1,D0)
m0=4*10**8
assert m0>315*D0 and 1576*D0<F(3,2)**53 and F(112,D0)<d('.00010')
for j,vals in enumerate([
[14.06,2.31,4.45,2.732,32,.8995,.246,.11429,-.11165,28.121,2.979,9.363,9.339,31.334,31.965,.000385],
[15.15,2.335,4.49,3.07,34.3,.8915,.199,.12251,-.12136,30.301,3.27,10.460,10.36,34.012,33.507,.000948]
]):
    q,M,P,U,c,x,B,g,beta,C,G,Jmin,Emax,v0,v1,gap=ds(*vals)
    assert c/280+2*h<g
    assert 1-(2*q+3*h)/280>x and 2*q+3*h<C
    assert 2/(1-(q+2*h)/280)<d('2.12')
    assert 2*(q+h)+d('2.57')<d('32.88')
    assert 280-2*(q+h)-3*d('2.57')>d('32.88')
    assert -C/(280-C)>beta and C/(1-C/280)<[d(31.261),d(33.979)][j]<c
    if j==0:
        assert g*20/7+3*h<d('.32655')<4*(B-h)/3-2*h
        assert B==12*d('.0205')
        assert 1-d('1.8')*B-8*h>d('.55719')
        assert d('.0205')-h-d('.00010')>d('.020398')
        X=F(0)
        for i in range(1,13):
            z=d('.55719')-d('.0205')*i+g
            r=x*d('.020398')/(1-x*(d('.0205')*(i-1)-d('.000001')))
            assert 1-z-x*d('.0205')*(i-1)>0 and z>g and 0<r<1
            X=(1-r)*X+r*z-d('.00010')
            if i%3==0:
                assert X>ds(.03438,.06521,.09225,.11526)[i//3-1]
        assert X>g
    else:
        assert g<d('.124') and 1-2*B-3*h>d('.60199')
        X=(B-d('.000101'))*x*(d('.60199')+g)-d('.00010')
        assert X>d('.12836')>g
    assert 4/x<P
    assert q-P-h-B>Jmin>Emax>2*(M+h)+P+h+B+[d('.124')-c/315,F(1)][j]
    assert q+h-P-(B-h)*j<d('10.5') and 2*B<U and U+h<2*M+P-1-g
    assert 3*(P+h+B+g)+d('2.12')+[g*13/7+3*h,-d('.124')][j]+6*h-1<ds(15.764,15.431)[j]
    if j==0:assert 3*(P+h)+d('2.12')+6*h<d('15.471')
    T=lambda z,G,w:(1-z)*C+(d('15.77')+z+4*G)*(z+w)
    assert T(beta,G,g)<v0<c and T(1,G,g)<v1<c and U+h+max(g,B)<G
    assert max(T(z,d('10.5'),d('.280001')) for z in (1,beta))<d('75.226')<d('.28')*280
    assert 2*(1+d('.28')+h)<d('2.57')
    if j==0:assert 2+g+2*B+d('.124')<=d('2.73029')<U
    else:assert 2+2*g+4*B<=d('3.04102')<U
    assert 2*(d('.28')+h)+h<d('.561')<2*(U-B)-h
    assert 6+8*(d('.28')+h)+h<d('8.241')<U+Jmin-2*B-h
    s=q+2*M+3*h
    assert 7*s<280 and F(1,2)-s/280-(1+F(1,m0))/M>gap
    print(j+1,*[float(v) for v in [X,T(beta,G,g),T(1,G,g),T(1,d('10.5'),d('.280001')),F(1,2)-s/280-(1+F(1,m0))/M]])
print('PASS')
