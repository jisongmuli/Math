"""sparse-midpoint210.md 的代数与根式向上复核。"""
from fractions import Fraction as F
from math import isqrt
a,e,D,l0,B,cap,g,c0 = map(F,['.05999','.00021','.044','.00954','19.84','.04198','2.45','1.11804'])
t=(1-e)/120-F(2,3*10**8)
assert a- F('2.0005')*e/t> F('.009566')>l0+4*B/10**8
assert (F('.870')-25*t)/(4*t)>F('19.855')>B
assert D**2>4*(F('2.30')*e+F(1,10**8))
H=2*a+F('5.6')*D
assert c0**2>F(5,4) and 5*c0<F('5.6') and c0*D<a
assert H<F('.367') and 4*H+4*a<2-g*D
assert 2*a>F('2.25')*D and a+F('.89')*D>F('2.25')*D
assert a+c0*D+2*H<2*F('.423')
def low(p,q,r):
    x = D if not p else max(0,min(D,-q/(2*p)))
    return p*x*x+q*x+r
assert low(B,-F('.8625'),l0)>0 and cap>F('.8625')*D
for n,k in [(3,2*a),(14,0)]:
    for r,q in [(2*a,g),(0,F('5.5'))]:
        assert low(n*B,-q,k+n*l0-r)>0 and k+n*cap>r+q*D
for r,q,fr,fc in [(2*a,g,F('.05088'),F('.22016')),(0,F('5.5'),F('.24915'),F('.17750'))]:
    v=[]
    for i in range(2,14):
        m=i-2; S=m*(i+3)//2
        lin=-(F('6.825')+q*m); con=1-5*a-m*r
        v.append((low(S*B,lin,con+S*l0),con+S*cap+lin*D))
    x,y=(min(s) for s in zip(*v))
    assert x>fr and y>fc
    print('minimum:',x,y)
def root(t):
    h=10**14
    return F(1+isqrt(t.numerator*h*h//t.denominator),h)
def Q(x):
    return (root(x*x+4)-x)/2
for row in ['.725 0 .20631 .64176 .76627 .68339',
            '.89 0 .22653 .61869 .81601 .75434',
            '.89 .8 .22653 .61869 .72701 .66534',
            '1.11804 .8 .27043 .63379 .82035 .76411']:
    c,r,*bounds=map(F,row.split()); u=1-r*c*c
    f=lambda j:Q(F('5.6')-j*c)
    p=max(sum((f(i)+f(i+1))/2**(i+1) for i in (1,2,3)),sum(f(j+2)/2**j for j in (2,3)))
    z=(p,c/8+1/(4*c)+p,c/4+u/(8*c)+2*p,(9*c/8+u/(4*c)+p)/2)
    assert all(x<y<F('.8625') for x,y in zip(z,bounds))
    print('cells:', *map(float,z))
print('OK')

