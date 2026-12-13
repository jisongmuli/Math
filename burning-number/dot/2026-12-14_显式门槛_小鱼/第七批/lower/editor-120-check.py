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
    if j==d(.1):
        assert Ccap*E<d(.04) and d(1.73)*Ccap*E<Jcap
    else:
        assert Ccap*E<Jcap
    print('j,cut, g, h1min, h0min, B, r, W, FC, L, cost:',*(float(v) for v in (j,cut,g,hmin,hconst,(2+c)*mb*p-4*al,2-A(s,P),W(s,P),FC,L,cost)))
row(.1,5,.253,.753,6,.282,63,10,.64,1.065,17.4,.156,60.5,.937,2,1,69,.015)
row(.015,4,.265,.88,2,.781,16.2,3,.64,1.065,12.53,.046,28.9,.979,2.025,1.05,35.2,.0044)
row(.0044,3,.3425,.952,3.4,.868,10.7,3,.657,1.023,5.14,.0158,12.64,.986, .970,1.055,15.5,.002,True)
row(.002,3,.3375,.95,3.4,.919,10.1,3,.662,1.012,5.066,.0084,12.28,.987, .987,1.025,14.76,.002,True)
assert d(10.1)*u<d(20.22)
print('PASS')

