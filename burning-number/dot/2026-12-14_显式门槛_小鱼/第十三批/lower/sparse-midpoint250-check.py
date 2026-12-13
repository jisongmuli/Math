"""Exact scalar checks for sparse-midpoint250.md. All decimal inputs are rational."""
from fractions import Fraction as F
from math import isqrt
def upper_sqrt(x):
    h=10**14
    return F(1+isqrt(x.numerator*h*h//x.denominator),h)
def qmin(p,q,r,a,b):
    x=max(a,min(b,-q/(2*p))) if p>0 else (b if q<=0 else a)
    return p*x*x+q*x+r
a,e,D,l0,b,cap,cmax=map(F,['.05649','.00025','.04670','.01146','15.18','.039','1.11804'])
L=160000000
j=F(1,10**8)
t=(1-e)/90-F(2,L); q=F('2.0005')*e; u=F('2.18')*e
assert D**2>4*(u+j) and cap>5*D/6 and 4*l0*b>F(25,36)
assert a-cap==F('.01749') and a-q/t>F('.011467')>l0+4*b*j
assert (F('.870')-F('17.5')*t)/(4*t)>F('15.20')>b
for c,v0,v1 in [(F('.66'),F(0),F('.1024')),(F('.71875'),F('.1024'),F('.19140625')),
                (F('.75'),F('.19140625'),F('.25')),(F('.8'),F('.25'),F('.512'))]:
    assert v1<=F('.8')*c*c
    if c<F('.8'): assert (2*c-1)**2>=v1
    assert 2*c+upper_sqrt(1-v0)<=F('2.5') and c+upper_sqrt(1-v0)<=F(5,3)
assert F(6)<F('2.5')**2 and F(9,4)<F(5,3)**2
assert 4*(1-F('.66')**2)/F('3.2')**2<F('.26') and 4*(1-F('.8')**2)/9<=F('.16')
for c,r in [(F('.66'),F('1.84')),(F('.8'),F('1.41'))]:
    assert qmin(F(1),-r/2,r*c-1,0,1)>0
assert F('1.6')-upper_sqrt(F(2))>F('.185') and upper_sqrt(F('.8'))*F('.8')<F('.716')
assert F('.698')**2+F('.716')**2<1<F('.70')**2+F('.716')**2
assert F('.902')+F('.716')**2/F('.185')<4
cuts=list(map(F,['.16','.4','.55','.64','.675','.70']))
for x,y in zip(cuts,cuts[1:]):
    assert (1-x*x)/F('.716')+(1-y*y)/(F('.884')-y)+F('.884')-x<F('3.83')
H=2*a+F('5.6')*D
assert cmax*cmax>F(5,4) and cmax*D<a and 5*cmax<F('5.6')
assert H<F('.375') and 4*H+4*a+F('2.5')*D<2
assert F(2)*a>F(2)*D and (4+upper_sqrt(F('.75')))*D<2*a+F('2.5')*D
assert F('1.2')*D<a and a+cmax*D+2*H<2*F('.431') and H+2*a+6*cmax*D<2*F('.41')
assert qmin(14*b,-F('2.5'),14*l0-2*a,0,D)>0 and 14*cap>2*a+F('2.5')*D
v=[]
for n in range(2,14):
    m=n-2; S=m*(n+3)//2
    lin=-(F('6.85')+F('2.5')*m); con=1-(5+2*m)*a
    v.append((qmin(S*b,lin,con+S*l0,0,D),con+S*cap+lin*D))
low=[min(t) for t in zip(*v)]
assert low[0]>F('.17551') and low[1]>F('.17646')
print('central:',*low)
def Q(y):
    return (upper_sqrt(y*y+4)-y)/2
for row in ['.66 0 .19947 .66076 .75334 .66038',
            '.8 0 .21493 .62743 .78611 .71372',
            '1.11804 .8 .27043 .63379 .82035 .76411']:
    c,r,*bounds=map(F,row.split())
    f=lambda i:Q(F('5.6')-i*c)
    p=max(sum((f(i)+f(i+1))/2**(i+1) for i in (1,2,3)),sum(f(j+2)/2**j for j in (2,3)))
    out=(p,c/8+1/(4*c)+p,c/4+(1-r*c*c)/(8*c)+2*p,(9*c/8+(1-r*c*c)/(4*c)+p)/2)
    assert all(x<y<F(5,6) for x,y in zip(out,bounds))
    print('small group:',*map(float,out))
assert q/(a-cap)<F('.029') and a-cap>F('17.5')*u
assert (1-(1-q)*F('.976')**2)/F('.024')<2
for t,gv,hv in [(F(0),F('.71691'),F('.87049')),(F('.029'),F('.15097'),F('.36376'))]:
    x=t+F(2,L)
    d=F('.911')*(1-q-2*x)
    h=(u/F('.35')+F('3.65')*q+F('.065')*(1-d))/F('1.52')
    g=lambda n:d-F('15.2')*x-2*n*h
    G=1/(F(3,256)/g(16)+sum((F(1,(n-1)**2)-F(1,n*n))/g(n) for n in range(2,17)))
    assert g(16)>gv and G>hv>F('.870')-F('17.5')*t
    print('window:',float(g(16)),float(G))
print('PASS')
