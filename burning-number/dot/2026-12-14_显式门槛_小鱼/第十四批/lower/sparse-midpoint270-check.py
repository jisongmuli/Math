"""Exact scalar checks for sparse-midpoint270.md. All decimal inputs are rational."""
from fractions import Fraction as F
from math import isqrt
def upper_sqrt(x):
    h=10**14
    return F(1+isqrt(x.numerator*h*h//x.denominator),h)
def qmin(p,q,r,a,b):
    x=max(a,min(b,-q/(2*p))) if p>0 else (b if q<=0 else a)
    return p*x*x+q*x+r
a,e,D,l0,b,cap,cmax=map(F,['.05599','.00027','.04853','.01166','14.32','.03969','1.11804'])
L=160000000
j=F(1,10**8)
t=(1-e)/82-F(2,L); q=F('2.0005')*e; u=F('2.18')*e
assert D**2>4*(u+j) and cap>49*D/60 and 4*l0*b>F(49,60)**2
assert a-cap==F('.01630') and a-q/t>F('.01168')>l0+4*b*j
assert F('.700')/(4*t)>F('14.35')>b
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
assert F('.902')+F('.716')**2/F('.185')<4
cuts=list(map(F,['.16','.4','.55','.64','.675','.70']))
for x,y in zip(cuts,cuts[1:]):
    assert (1-x*x)/F('.716')+(1-y*y)/(F('.884')-y)+F('.884')-x<F('3.83')

H=2*a+F('6')*D
assert cmax*cmax>F(5,4) and cmax*D<a and 5*cmax<F('6')
assert H<F('.404') and 4*H+4*a+F('2.45')*D<2
assert F(2)*a>F('1.93')*D and (K+upper_sqrt(F('.7975')))*D<2*a+F('2.45')*D
assert F('1.13')*D<a and a+cmax*D+2*H<2*F('.459') and H+2*a+6*cmax*D<2*F('.421')
assert qmin(14*b,-F('2.45'),14*l0-2*a,0,D)>0 and 14*cap>2*a+F('2.45')*D
v=[]
for n in range(2,14):
    m=n-2; S=m*(n+3)//2
    lin=-(F('7.225')+F('2.45')*m); con=1-(5+2*m)*a
    v.append((qmin(S*b,lin,con+S*l0,0,D),con+S*cap+lin*D))
low=[min(t) for t in zip(*v)]
assert low[0]>F('.17864') and low[1]>F('.15306')
print('central:',*map(float,low))
def Q(y):
    return (upper_sqrt(y*y+4)-y)/2
for row in ['.63 0 .182 .664 .722 .645',
            '.8 0 .19627 .60877 .74878 .70439',
            '1.11804 .8 .23647 .59983 .75244 .74713']:
    c,r,*bounds=map(F,row.split())
    f=lambda i:Q(F('6')-i*c)
    p=max(sum((f(i)+f(i+1))/2**(i+1) for i in (1,2,3)),sum(f(j+2)/2**j for j in (2,3)))
    out=(p,c/8+1/(4*c)+p,c/4+(1-r*c*c)/(8*c)+2*p,(9*c/8+(1-r*c*c)/(4*c)+p)/2)
    print('small group:',*map(float,out))
    assert all(x<y<F(49,60) for x,y in zip(out,bounds))
assert q/(a-cap)<F('.034') and a-cap>F('15')*u
assert (1-(1-q)*F('.976')**2)/F('.024')<2
s0,s1,pad,fz=map(F,['.46','.82','1.25','.056'])
den=s0+s1-2*fz-2*(s1-(pad+fz)/2)**2/(s1-s0)
print('den',float(den))
for t1 in [t,F('.034')]:
    x=t1+F(2,L)
    d=F('.920')*(1-q-2*x)
    h=(u/(s1-s0)+(2+s1+s0)*q+fz*(1-d))/den
    g=lambda n:d-(F('8.23')+F(4,n-1))*x-2*n*h
    G=1/(F(3,400)/g(20)+sum((F(1,(n-1)**2)-F(1,n*n))/g(n) for n in range(2,21)))
    assert min(g(n) for n in range(2,21))>0 and G>F('.700')-15*(t1-t)
    vg=('.71175','.43206','.70166') if t1==t else ('.39604','.11914','.39336')
    assert g(2)>F(vg[0]) and g(20)>F(vg[1]) and G>F(vg[2])
    print('window:',float(g(2)),float(g(20)),float(G))
A=F('.1855');c=F('.122')
assert c>F('2.45')*D and (A+sum(max(2*A-i*c,0) for i in range(6)))<1-F('1.225')*D
assert (A-c)*((2*F('.01039')-F(1,82))*(1-e)-F(1,L))>q
print('PASS')
