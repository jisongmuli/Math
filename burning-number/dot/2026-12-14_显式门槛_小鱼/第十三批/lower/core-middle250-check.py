# Exact check for core-middle250.md, based on the redteam-210 identities.
from fractions import Fraction as F
from math import isqrt
def d(v): return F(str(v))
def ds(*args): return tuple(d(x) for x in args)
def slow(y): return F(isqrt(int(y*10**70)),10**35)
def sup(y): return slow(y)+F(1,10**35)
e=d('0.00025')
k=16*10**7
R=1-e
u=d('2.001')*e
M=d('2.065')
m=lambda t:(1-t*t)/(R-t)
c=d('0.0226')
assert ((R**-2-1)*(k-2)+2/R**2)/(k-2-90)<u
assert m(1-c)<2 and 2*e/(c-e)<c
assert F(64,31)<M
U=d('.0272')
pc=3
for b,p,a,l,alpha,z,g,lim in [
    (10.95,16,0.0242,0.338,0.3386,0.3779,0.15146,0.027),
    (11.23,16,0.0254,0.355,0.3556,0.39691,0.147972,0.02848),
    (11.71,16,0.027,0.377,0.3776,0.4215,0.142288,0.03072),
    (12.32,16,0.0285,0.398,0.3986,0.44498,0.135738,0.03331),
    (12.95,15,0.0323,0.419,0.4196,0.46846,0.128568,0.03806),
    (14.1,15,0.0339,0.439,0.4396,0.49082,0.119036,0.04259),
    (15.01,14,0.0377,0.451,0.4516,0.50424,0.111596,0.04652),
    (15.8,14,0.0383,0.459,0.4596,0.51318,0.106629,0.04953),
    (16.28,13,0.0424,0.465,0.4656,0.51989,0.10289,0.05208),
    (16.74,13,0.0427,0.469,0.4696,0.52436,0.100433,0.05386),
    (16.55,13,0.0437,0.48,0.4806,0.53666,0,0.05389),
    (16.58,13,0.046,0.505,0.501,0.56461,0,0.05566),
    (16.8,14,0.044,0.527,0.501,0.58921,0,0.05672),
    (17.86,17,0.0627,0,0.501,0,0,0.06686),
]:
    b,a,l,alpha,z,g,lim=ds(b,a,l,alpha,z,g,lim)
    v=1-c-a
    Lm=2*b+d('.02')
    D=u*Lm
    y=v/2+alpha
    assert y<R and Lm<90
    rho=slow(U-2*e)
    mid=m(y)
    if l and y<=R-l/2: mid=min(mid,2*y+l)
    A=2*mid-2*v+pc*D
    t=min(alpha,2*R-3*alpha)
    assert 0<t<=alpha<v
    T=lambda x:2*e+((1-v+x)**2+max(0,1-v-x)**2)/2+(pc*alpha+A)*D
    if 5*alpha<=2*R:
        assert t==alpha
        kappa=max(0,3-R/alpha)
        Aa=min(A,(2*T(t)-(1-kappa)*A*D)/alpha)
    else:
        Aa=min(A,((alpha-t)*A+2*T(t)+T(0))/alpha)
    assert rho>1-v and rho>2*e and D>4*e and alpha>4*D
    if l:
        assert z*z>=5*l*l/4 and 0<z<1 and (p-2)*a>l+2*e
    if g or (l and alpha>l+2*e):
        assert alpha>l+2*e
    else:
        for n,f in ([(p,a),(pc,alpha)] if not l else [(pc,alpha)]):
            assert n*f<2 and (n-1)*f-1>2*e/((n-2)*f/2-e)>0
    gate=min(3*(1-rho),1-rho+2*(z+4*D)) if l else 3*(1-rho)
    bound=4*e*rho+(1-v)**2+(gate+Aa)*D
    assert bound<lim<U
    print('window',float(b),float(bound))
    h=1-32*e-a; W=1+a+c
    assert M>2 and a<d('.25') and p*D<1
    if g:
        r=1-z; lo=max(0,r-z);step=(r-lo)/8
        assert r*r/2>=g and 2*a+l<1-g and a<R-l/2
        for i in range(10):
            L=1+F(i,10); H=L+F(1,10);mid=(L+H)/2
            def Q(j,x):
                if j==1:return l*l/x
                if j==2:return 4/(4*R-x)-x
                return 0
            totals=[r*r/2,r*r/2]
            for j in range(8):
                x=lo+j*step;y=x+step
                def gain(typ,ell):
                    if typ==0:return 0
                    return z*step-(max(0,z-x)**2-max(0,z-y)**2)/2-step*(Q(typ,ell-x)+Q(typ,ell-y))/2
                typ=max([0,2,1],key=lambda k:gain(k,mid))
                for k,ell in enumerate([L,H]): totals[k]+=gain(typ,ell)
            assert totals[0]>=g*L and totals[1]>=g*H
        vals=[]
        for L in (b,Lm):
            B=p*u*L;A0=M-2+2*g;C=M-1+g+B-h
            assert C>0
            Dg=max((C+h)**2/4,A0*h/2+max(0,C+h-(A0+h)/2)**2/2,
                   C*(W+B)+max(0,A0-C+h)**2/8,
                   C*(W+B)+max(0,A0-C)*v)
            Z=g*L-B-u*L*(1+(b-2)/(b-6))-1-d('16.5')*e*L/R**2-Dg
            vals.append(Z)
            assert Z>d('.0025')
        print('gap',float(min(vals)))
    else:
        B=p*u*b
        J1=1+(M-2)*h/2+(M-1+B)**2/4+B
        J2=1+(M-h-1)*(W+B)+h*h/8+B*(1+W+B)
        qf=(3*u*(b-2)/(b-6)+max(J1,J2)/b+d('16.5')*e/R**2)/(1-2/b-p*u)
        assert qf<d('.10984')
        print('qf',float(qf))
    U=l*l/4
print("PASS")
