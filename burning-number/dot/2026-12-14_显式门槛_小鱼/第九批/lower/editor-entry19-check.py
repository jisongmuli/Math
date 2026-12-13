# Rational verification of editor-entry19.md. All inequalities exact.
from fractions import Fraction as F
def d(x):return F(str(x))
def ds(*xx):return tuple(map(d,xx))
def twig(k,xi,B,l0,t,K,w):
    k,xi,B,l0,t,K,w=ds(k,xi,B,l0,t,K,w)
    assert xi*(1-xi*k)>2+xi*k
    assert l0*(1-l0)>k*(2+l0*(1-l0))
    assert xi*k<1-l0 and (1+l0)/(1-l0)<K
    f=2+xi*xi*k/2
    G=lambda y:(xi*xi*k+(2+xi*k)*y)/(2-(xi+y)*k)
    b0=G(2+f*t/(1-t));assert 3*t-2*b0*k>2 and b0*k<t 
    b=b0
    for it in range(3): b=G(2+f*b*k/(1-b*k))
    assert b<B
    W=(1+f*k/2)/(1-(1-t+B*k)/2)
    assert 2-(xi+2)*k-f*k/(1-B*k)-W>w
    assert f*k/w<l0
    J=K*(2+B+f*B*k/(1-B*k))/(2-(xi+B)*k)
    print('twig: cap, b0, b, W, J coefficient',*(float(v) for v in (k,b0,b,W,J)))
    return J
def passrow(j,p,a,T,lam,gg,h1,h0,tau,c,B0,r,FC,Lc,nu=0,K=1,C0=0,res=0,w0=0,wm=3,lcut=1.006,Jmul=0):
    j,a,T,lam,gg,h1,h0,tau,c,B0,r,FC,Lc,nu,K,C0,res,w0,wm,lcut,Jmul=ds(j,a,T,lam,gg,h1,h0,tau,c,B0,r,FC,Lc,nu,K,C0,res,w0,wm,lcut,Jmul)
    if Jmul:assert Jmul*E<=j
    phi=F(5,2) if w0 else p
    al=bool(nu)
    z=2/lam; s=1-lam*e; P=2+z
    ma=F(1); mb=ma/R**2
    assert a-R**2*a**2<d(.12)
    assert 1+2*j/((p-2)*a)<p*a*R**2 and (p-2)*a<2
    assert T-a>=F(1,2) and a<=d(.36)*T
    assert a<=(1-tau)*s and s-a>F(1,2)
    g=2*ma-2*(mb-a)*(j/(1-T)+1)/(1+T-2*a)
    assert g>gg>0
    assert max(p/R**2,d(3.065)*mb*p/gg)<h1 and max(2*mb,(ma+2*a*(ma*d(3.065)-gg))/gg)<h0
    u1=u+nu
    h=h1*u1
    assert h0+nu*h1<h
    B=(2+c)*phi*mb-2*(phi-1)*al
    rmin=2-2*ma+(mb-s)*P/(s-a)
    W=ma+(2*a+2*lam*e*al)*(ma*c+(mb-s)*P/(s-a)+P)
    assert W<4 and B<B0 and rmin<r
    b=B0+h1*r
    if al:
        assert tau*(c-c*c/4)>F(1,2)
        assert tau/2+tau**2/(2*(1+tau))>tau-tau**2/2
        assert 2-tau-tau*(2-tau)**2/4>1
        assert 1+j/d(.75)<wm*a and wm>=3
        assert K*(2+wm*lam)<C0 and u1*z<2
        nmin=res**2*C0**2*E/(2*R*s*(2-res*C0*E))
        assert nmin<nu
        if w0:
            assert Jmul
            assert 1+2*j/(2-lcut)<2*w0
            assert (lcut*R**2-1)*(2-lcut)>2*j
            assert ((2-res*C0*E)*R**2-1)*res*C0>2*Jmul
            C=(1+c)*mb
            val=w0*(s-C)+a*(C*R**2-w0)
            assert val>C0*E*w0/R**2
            print('low mass, threshold',float(val),float(C0*E*w0/R**2))
        fc=max(4+(r+z)*h0+(b+z*h1)*nu,(1+z)*(2+z+p*nu)/R**2)
        f1=u1*b+(u1*h1*z-2*b+u)**2/(8*h1*z)+lam/(2*R)
        f2=p*u1/R**2+u+lam/R
    else:
        fc=max(4+(r+z)*h0,P**2/R**2)
        f1=u*b+max(0,u*h1*z-2*b)**2/(8*h1*z)+lam/R
        f2=P*p*u/R**2+lam/R
    L=1-(2+h*(1+P/(s-a))+u)*E
    print('j,g,B,r,W,fc,f1,f2,L,h,C',*(float(v) for v in (j,g,B,rmin,W,fc,f1,f2,L,h,(FC*K+(0 if al else u))/Lc)))
    assert max(fc,f1,f2)<FC and L>Lc
    if al:assert FC*K/Lc<C0
    else:assert (FC+u)/Lc<C0
    return h
e=d(.000160);E=e+F(1,10**9);R=1-e;u=d(2.001)
assert 2/R<u
passrow(.19,11,.123,.623,14,.0835,405,22,.64,1.065,33.73,.0063,91,.552,C0=169)
assert 169*E<d(.0271)
o=d(.0271)
xi=d(.06)
assert xi*(1-xi)>o*(2+xi*(1-xi))
assert (1+xi)/(1-xi)*o<d(.12)
G=lambda q:(xi**2+(2+xi)*q)/(2-xi-q)
b=G(8*o)
print('b0',float(b))
assert b<d(.28)
for cap in ds(.09,.07,.068):
    b=G(2*o/(1-b));print('b',float(b))
    assert b<cap
W=(1+o)/(1-(d(.25)+b)/2); w=2-xi-2*o/(1-b)-W
print('W,w',float(W),float(w))
assert W<d(1.23) and w>d(.65)
J=(2*o/(1-b)+xi+W/2*(b-xi+2*o/w))/2
print('J',float(J));assert J<d(.10)
assert 3*d(.75)-2*d(.068)>2
assert (2*o/(1-d(.068))+d(.068)+2*o/d(.65))/2<d(.105)
print('PASS')

