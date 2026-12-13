# Rational checks for editor-120.md, adapted from redteam-chi-check.py.
from fractions import Fraction as F
def d(v): return F(str(v))
def ds(*args): return tuple(d(v) for v in args)
e=0
R=1
u=d('2.001')
def branch(cq,cf,K,eta,Q,z,w,ww,oq,of,oe,z1,z2,W1,W2,s,Bq,Bf,Be):
    cq,cf,K,eta,Q,z,w,ww,oq,of,oe,z1,z2,W1,W2,s,Bq,Bf,Be=ds(cq,cf,K,eta,Q,z,w,ww,oq,of,oe,z1,z2,W1,W2,s,Bq,Bf,Be)
    assert 2*K+4*e<eta*(1-eta)
    assert d('2.25')/cq<=2 and cf>=1 and 2*K/cq<=Q
    C=(1+eta)/(1-eta-2*e)
    assert 1/(1-K)<of and C*(1+eta)<oq and (1+C)*(1+eta)/2<of and 1+C<oe
    G=lambda x:4*e+(eta**2+(2+eta)*x)/(2-eta-x)
    assert 2*G(Q)<z*z
    assert G(2*K/d('.3'))<d('.7')-z
    assert G(2*K/(1-z))<z1 and G(2*K/(1-z1))<z2
    T=2*K/(1-z2)
    assert (1+K)/(R-(d('.3')+z2)/2)<W1 and 2-eta-T-W1>w
    assert (1+K)/(R-(z2+2*K/w)/2)<W2<2*s and 2-eta-T-W2>ww
    A=eta/(2-eta-T)
    C0=(2+eta)/(2-eta-T)
    assert 4*e+eta**2/(2-eta-T)+2*K*max(C0/(1-z2),1/ww)<2*s-1-z2
    C1=C0/(1-A)
    assert 1+C1<Bq<oq
    assert max((C1+2*s-1)/(1-z2),s*(1+C1)/(1-z2),1/((1-A)*ww))<Bf<=of
    assert 2+4/(1-A)<Be<=2*oe
    print('double coefficients',*(float(x) for x in [1+C1,max((C1+2*s-1)/(1-z2),s*(1+C1)/(1-z2),1/((1-A)*ww)),2+4/(1-A)]))
branch(2,1,.04,.088,.04,.32,.50,.61,3.46,1.73,3.11,.145,.115,1.313,1.206,.63,2.205,1.723,6.204)

branch(2.025,1.05,.0044,.009,.0044,.097,.79,.966,2.025,1.05,3.02,.010,.0091,1.189,1.015,.5094,2.019,1.049,6.02)
branch(2.012,1.022,.002,.0041,.002,.066,.808,.984,2.012,1.022,3.01,.0044,.0041,1.183,1.007,.5042,2.009,1.0219,6.01)

# Signed recovery
for kk,cf,sf,delta in ((.0044,1.05,1.055,.009),(.002,1.022,1.025,.0045)):
    k,c,c1,h=ds(kk,cf,sf,delta)
    assert (1+h)/(1-h)<c1
    assert h*(1-h)>2*k
    assert c*h<2*(1-h)*(c1-c)
# Upper endpoints of errors, D lower bound
e=d(.000120); E=e+F(1,10**9); R=1-e
assert 2/R<u
def row(j,p,a,T,lam,G,h1,h0,tau,c,B0,r,Fcap,Lcap,cq,cf,Ccap,Jcap,al=False):
    j,a,T,lam,G,h1,h0,tau,c,B0,r,Fcap,Lcap,cq,cf,Ccap,Jcap=ds(j,a,T,lam,G,h1,h0,tau,c,B0,r,Fcap,Lcap,cq,cf,Ccap,Jcap)
    M=lambda x:1+j/(1-x)
    cut=M(1-(p-2)*a/2)
    assert cut<p*a*R**2 and (p-2)*a<2
    ma=M(a); mb=ma/R**2
    A=lambda v,m:2*ma-(mb-v)*m/(v-a)
    W=lambda v,m:ma+(2*a+2*lam*e*al)*(ma*c+(mb-v)*m/(v-a)+m)
    g=2*ma-2*(mb-a)*(j/(1-T)+1)/(1+T-2*a)
    assert g>G>0 and T<1 and T-a>=F(1,2) and d('.36')*T>=a
    hmin=max(p/R**2,d(3.065)*mb*p/G)
    hconst=max(2*ma/R**2,(ma+2*a*(ma*d(3.065)-G))/G)
    assert h1>hmin and h0>hconst and h0<h1*u
    h=h1*u
    sp=2/lam;s=1-lam*e;P=2+sp
    assert a<=(1-tau)*s and s-a>F(1,2)
    assert W(s,P)<4 and 2-A(s,P)<r and (2+c)*mb*p-4*al<B0
    b=B0+h1*r
    if al:
        assert p==3 and tau*(c-c*c/4)>F(1,2)
        assert tau/2+tau*tau/2/(1+tau)>tau-tau*tau/2
        assert 2-(2-tau)*tau>1 and 2-tau-tau*(2-tau)**2/4>1
        assert (cq+cf)*(2+lam)<13 and cf*(2+3*lam)<13
        assert M(F(1,4))<3*a and 4/(F(1,2)*F(7,2))<3
        assert sp*u<2
        trick=(u*h1*sp-2*b+u)**2/(8*h1*sp)
        FC=max(b*u+trick+lam/2/R,3*u/R**2+u+lam/R,(1+sp)*(2+sp)/R**2,4+h0*(r+sp))
    else:
        assert tau==d(.64) and c==d(1.065)
        trick=max(u*h1*sp-2*b,0)**2/(8*h1*sp)
        FC=max(b*u+trick+lam/R, P*p*u/R**2+lam/R,4+h0*(r+sp),P**2/R**2)
    L=1-(2+h+P*h/(s-a)+u)*E
    cost=(cq*u+cf*Fcap)/Lcap
    assert FC<Fcap and L>Lcap and cost<Ccap
    if j>=d(.1):
        assert Ccap*E<d(.04) and d(1.73)*Ccap*E<Jcap
    else:
        assert Ccap*E<Jcap
    print('j,cut, g, h1min, h0min, B, r, W, FC, L, cost:',*(float(v) for v in (j,cut,g,hmin,hconst,(2+c)*mb*p-4*al,2-A(s,P),W(s,P),FC,L,cost)))
row(.16,10,.131,.631,14,.162,226,14,.64,1.065,36.31,.092,129,.81,2,1,165,.10)
# Fraction audit of editor-wings.md; no dependencies.
from fractions import Fraction as F
d=lambda r:F(str(r))
def A(*vals):return tuple(d(v) for v in vals)
j0,R0,em,K,u=A(.001772,.99988,.000120001,1.01,2.001)
cxi,cb,cr=A(2.02,2.03,4.05)
assert (1+d(.0045))/(1-d(.0045))<K
assert d(.0045)*(1-d(.0045))>j0*(2+d(.0045)*(1-d(.0045)))
assert cxi*(1-cxi*j0)>2+cxi*j0
assert 2+cxi*cxi*j0/2<d(2.004)
G=lambda t:(cxi**2*j0+(2+cxi*j0)*t)/(2-(cxi+t)*j0)
b=G(2+9*d(2.004)); assert b<d(20.5)
for cap in [d(2.1),cb]:
    t=2+d(2.004)*b*j0/(1-b*j0); b=G(t)
    assert b<cap
assert cr==cxi+cb
assert 3*(d(.9)-d(20.5)*j0)>2
assert cb*j0<d(.0036)
W=(1+d(2.004)*j0/2)/d(.9482)
assert W<d(1.06)
assert 2-cr*j0-d(2.004)*j0/(1-cb*j0)-W>d(.92)
assert d(2.004)*j0/d(.92)<d(.0045)
print('B/j, W',float(b),float(W))
a,T,tau,c,lam,w0=A(.343,.954,.656,1.026,3.3,.503)
s=1-lam*(1-R0); z=2/lam; P=2+z
assert 1+2*j0/(2-d(1.006))<2*w0
assert (d(1.006)*R0**2-1)*(2-d(1.006))>2*j0
assert ((2-cr*j0)*R0**2-1)*cr>2
assert a<d(.36)*T and a<(1-tau)*s and T-a>F(1,2) and s-a>F(1,2)
assert tau*(c-c**2/4)>F(1,2) and tau/2+tau**2/(2*(1+tau))>tau-tau**2/2
assert 2-tau-tau*(2-tau)**2/4>1
assert 1+2*j0/a<3*a*R0**2 and 1+j0/d(.75)<3*a
assert K*(2+3*lam)<d(12.1)
assert d(12.5)*em<d(.001501)
def row(J,j,nu,gcap,B0,r,FC,lc,C):
    J,j,nu,gcap,B0,r,FC,lc,C=A(J,j,nu,gcap,B0,r,FC,lc,C)
    assert J*em<j<=j0
    nmin=cr**2*J*J*em/(2*R0*s*(2-cr*j))
    assert nmin<nu
    ma=1+j/(1-a);mb=ma/R0**2
    g=2*ma-2*(mb-a)*(j/(1-T)+1)/(1+T-2*a)
    assert g>gcap and 3*d(3.065)*mb/gcap<10
    assert (ma+2*a*(ma*d(3.065)-gcap))/gcap<3 and 2*mb<3
    t=(1+c)*mb
    value=w0*(s-t)+a*(t*R0**2-w0)
    assert value>j*d(.506) and w0/R0**2<d(.506)
    assert F(5,2)*(2+c)*mb-3<B0
    assert 2-2*ma+(mb-s)*P/(s-a)<r
    assert ma+(2*a+2*lam*(1-R0))*(ma*c+(mb-s)*P/(s-a)+P)<4
    a1=u+nu; b=B0+10*r; h=10*a1
    assert a1*z<2 and h>3+10*nu
    L=1-(2+h*(1+P/(s-a))+u)*em
    f1=a1*b+(a1*10*z-2*b+u)**2/(80*z)+lam/(2*R0)
    f2=3*a1/R0**2+u+lam/R0
    f0=max(4+(r+z)*3+(B0+(r+z)*10)*nu,(1+z)*(2+z+3*nu)/R0**2)
    assert max(f1,f2,f0)<FC and L>lc and K*FC/lc<C
    print('J,nu_min,g,unmarked,F0,F1,F2,L,C',*(float(t) for t in (J,nmin,g,value,f0,f1,f2,L,K*FC/lc)))
row(14.76,.001772,.108,.924,4.588,.0079,12.13,.986,12.5)
row(12.5,.001501,.078,.930,4.585,.0071,11.91,.987,12.2)
print('PASS')

