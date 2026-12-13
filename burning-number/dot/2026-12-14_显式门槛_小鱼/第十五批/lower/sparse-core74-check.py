"""Exact scalar checks for sparse-core74.md. All decimal inputs are rational."""
from fractions import Fraction as F
from math import isqrt
def upper_sqrt(x):
    h=10**14
    return F(1+isqrt(x.numerator*h*h//x.denominator),h)
def qmin(p,q,r,a,b):
    x=max(a,min(b,-q/(2*p))) if p>0 else (b if q<=0 else a)
    return p*x*x+q*x+r
a,e,D,l0,b,cap,cmax=map(F,['.05599','.0003','.05104','.01150','12.45','.042','1.11804'])
L=100000000
j=F(1,10**8)
t=(1-e)/74-F(2,L); q=F('2.0005')*e; u=F('2.17')*e
assert D**2>4*(u+j) and cap>F('.82')*D and 4*l0*b>F('.756')**2
assert qmin(b,-F('.82'),l0,F('.047'),D)>0
assert a-cap==F('.01399') and a-q/t>F('.01156')>l0+4*b*j
assert F('.678')/(4*t)>F('12.54')>b
assert 2*F('.63')+1<F('2.45') and 1+upper_sqrt(F(2))<F('2.45') and F('1.6')+upper_sqrt(F('.68'))<F('2.45')
assert F('.63')+1<F(49,30) and F('.5')+upper_sqrt(F(5,4))<F(49,30) and F('.8')+upper_sqrt(F('.68'))<F(49,30)
assert F(6)<F('2.45')**2 and F(9,4)<F(49,30)**2
K=F('3.86');c=F('.63')
assert qmin(c+2*K-F('.5'),-K*K/2-2*c*K,c*K*K-K,0,1)>0
assert qmin(F('1.5'),-(K-1)/2-c,c*(K-1)-1,0,1)>0
assert 2*K<(K-1)**2 and K*F('.36')/(K-F('.8'))**2<F('.16')
assert qmin(1,-F('1.84')/2,F('1.84')*c-1,F('.84'),1)>0
assert qmin(1,-F('1.41')/2,F('1.41')*F('.8')-1,0,1)>0
assert F('1.6')-upper_sqrt(F(2))>F('.185') and upper_sqrt(F('.8'))*F('.8')<F('.716')
assert F('.698')**2+F('.716')**2<1<F('.70')**2+F('.716')**2
assert F('.902')+F('.716')**2/F('.185')<F('3.68')
cuts=list(map(F,['.16','.4','.55','.64','.675','.70']))
for x,y in zip(cuts,cuts[1:]):
    assert (1-x*x)/F('.716')+(1-y*y)/(F('.884')-y)+F('.884')-x<F('3.83')

H=2*a+F('6')*D
assert cmax*cmax>F(5,4) and cmax*F('.047')<a and 5*cmax<F('6')
assert (cmax-F('.022'))*D<a and F('1.09')*D<a
assert H<F('.42') and F('6')*a+F('30.45')*D<2 and 8*D<=H
assert 2*a>F('1.93')*D and F('1.13')*F('.047')<a
assert a+cmax*D+2*H<2*F('.48') and H+2*a+6*cmax*D<2*F('.45')
assert 2*a>cmax*D and 5*F('.8')<=F('4.2') and H+D<1
assert F('2.25')<3*F('.756') and 2*F('.82')>F(49,30)
assert F('1.5')+F('.022')<2*F('.82') and F('1.5')<2*F('.756')
assert F('.664')+F('.044')<F('.756')
def Q(y):
    return (upper_sqrt(y*y+4)-y)/2
for row in ['.63 0 .182 .664 .722 .645',
            '.8 0 .19627 .60877 .74878 .70439',
            '.84 0 .20040 .60302 .75960 .72151',
            '1.11804 .8 .23647 .59983 .75244 .74713']:
    c,r,*bounds=map(F,row.split())
    f=lambda i:Q(F('6')-i*c)
    p=max(sum((f(i)+f(i+1))/2**(i+1) for i in (1,2,3)),sum(f(j+2)/2**j for j in (2,3)))
    out=(p,c/8+1/(4*c)+p,c/4+(1-r*c*c)/(8*c)+2*p,(9*c/8+(1-r*c*c)/(4*c)+p)/2)
    print('small group:',*map(float,out))
    assert all(x<y<(F('.82') if c==F('.84') else F('.756')) for x,y in zip(out,bounds))
for c,T1,T2 in [(F('.63'),F('.75531'),F('.68484')),(F('.8'),F('.73026'),F('.75526'))]:
    def price(C):
        return sum((Q(C-i*c)+Q(C-(i+1)*c))/2**(i+1) for i in (1,2,3))
    f1=c/8+1/(4*c)+price(F('4.2'))
    f2=(9*c/8+1/(4*c)+price(F('4.4')))/2
    print('special head:',float(c),float(f1),float(f2))
    assert f1<T1<F('.756') and f2<T2<F('.756')
assert q/(a-cap)<F('.043') and a-cap>F('15')*u
assert (1-(1-q)*F('.976')**2)/F('.024')<2
s0,s1,pad,fz=map(F,['.42','.80','1.25','.056'])
den=s0+s1-2*fz-2*(s1-(pad+fz)/2)**2/(s1-s0)
assert den>F('.994')
den=F('.994')
for t1 in [t,F('.043')]:
    x=t1+F(2,L)
    d=F('.920')*(1-q-2*x)
    h=(u/(s1-s0)+(2+s1+s0)*q+fz*(1-d))/den
    g=lambda n:d-(F('8.26')+F(4,n-1))*x-2*n*h
    G=1/(F(3,256)/g(16)+sum((F(1,(n-1)**2)-F(1,n*n))/g(n) for n in range(2,17)))
    assert min(g(n) for n in range(2,17))>0 and G>F('.678')-15*(t1-t)
    vg=('.69053','.47200','.67905') if t1==t else ('.26249','.06845','.26072')
    assert g(2)>F(vg[0]) and g(16)>F(vg[1]) and G>F(vg[2])
    print('window:',float(g(2)),float(g(16)),float(G))
print('PASS')
