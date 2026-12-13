# Rational checks for editor-70.md, adapted from redteam-chi-check.py.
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

branch(2.02,1.024,.0021,.0043,.0021,.066,.80,.984,2.02,1.024,3.01,.0046,.00427,1.183,1.007,.5045,2.01,1.024,6.01)
e=d('.00007')
E=e+F(1,10**9)
assert (2-e)/(1-e)<u
def dense(j,p,a,t,lam,h,F0,L0,C,cutcap,gcap,Jcap):
    j,a,t,lam,h,F0,L0,C,cutcap,gcap,Jcap=ds(j,a,t,lam,h,F0,L0,C,cutcap,gcap,Jcap)
    M=lambda t:1+j/(R-t)
    ma=M(a)
    cut=M(1-(p-2)*a/2)
    assert cut<cutcap<p*a and (p-2)*a<2
    s=1-lam*e
    P=2*(lam+1)/lam
    assert a<=d('.36')*min(t,s) and min(t,s)-a>F(1,2)
    B=d('3.065')*ma*p
    A=lambda r,m:2*ma-(ma-r)*m/(r-a)
    W=lambda r,m:ma+2*a*(ma*d('1.065')+(ma-r)*m/(r-a)+m)
    g=A(t,M(t))-M(t)
    assert g>gcap>0 and W(t,M(t))<4 and W(s,P)<4 and lam>4
    assert max(M(t),p*u,4/g,B*u/g)<h
    assert P>A(s,P)
    F1=(P-A(s,P))*h+B*u+lam+d('.004')
    assert lam/(1-e)<lam+d('.004') and max(F1,P*p*u+lam+d('.004'))<F0
    L1=1-(2+h+P*h/(s-a)+u)*E
    assert L1>L0
    cost=(2*u+F0)/L0
    assert cost<C and C*E<d('.04') and d('1.73')*C*E<Jcap
    print('broad',*(float(x) for x in (cut,g,B*u/g,F1,L1,cost)))
dense(.10,12,.101,.785,51,1400,243,.678,365,1.199,.0585,.046)
dense(.046,5,.23,.87,14,90,64,.975,70,1.134,.364,.009)
def chi(j,a,t,cr,cb,hr,gr,cF,cL,cC):
    j,a,t,cr,cb,hr,gr,cF,cL,cC=ds(j,a,t,cr,cb,hr,gr,cF,cL,cC)
    R=1-e
    s=1-2*e
    m=lambda v:1+j/(1-v)
    assert m(1-a/2)<R**2*3*a
    ma=m(a)
    ma2=ma/R**2
    B=d("3.065")*ma2*3
    A=lambda v,P:2*ma-(ma2-v)*P/(v-a)
    W=lambda v,P:ma+2*a*(ma*d("1.065")+(ma2-v)*P/(v-a)+P)
    g=A(t,m(t))-m(t)
    assert a<=d('.36')*min(t,s) and min(t,s)-a>F(1,2)
    assert g>gr and B<cb and max(3/R**2,B/g)<hr and max(W(t,m(t))/g,m(t)/R**2)<5
    assert W(s,3)<4 and 2-A(s,3)<cr
    assert 2/R<u and 9/R**2<d('9.002') and 9*u/R**2+u<d('20.023')<cF and 4+5*(1+cr)<cF
    # Upper bound on (v+hr*x)(u-2*x) from the vertex of the parabola.
    v=cb+hr*cr
    F1=v*u+(hr*u-2*v)**2/(8*hr)+u
    assert F1<cF
    h=u*hr
    L1=1-(2+h+3*h/(s-a)+u)*E
    assert L1>cL
    cost=(d("2.02")*u+d("1.024")*cF)/cL
    assert cost<cC and cC*E<d(".0021")
    print('chi',*(float(x) for x in [B,g,B/g,W(t,m(t))/g,W(s,3),2-A(s,3),F1,h,L1,cost]))
chi(.009,.351,.975,.038,9.33,16.1,.5827,23.2,.987,28.3)

assert d(1.005)/d(.995)<d(1.028)
assert d(1.024)*d(.005)<d(.004)*2*d(.995)
assert d(.005)*d(.995)>d(.0042)
from fractions import Fraction as F
d=lambda x:F(str(x))
e=d('.00007'); E=e+F(1,10**9); R=1-e; u=d('2.001')
j=d(.0021); a=d(.3376); t=d(.963); s=1-2*e
M=lambda v:1+j/(1-v)
ma=M(a); mb=ma/R**2
A=lambda v,m:2*ma-(mb-v)*m/(v-a)
g=A(t,M(t))-M(t)
r=2-A(s,3)
tau=d(.662);c=d(1.011); lam=d(3.4); s=1-lam*e; p=2/lam; h1=d(10.50); R=1-e
print('V',float(tau*(c-c*c/4)),float(tau/2+tau*tau/2/(1+tau)-(tau-tau*tau/2)))
B=3*(2+c)*mb-4
r=2-A(s,2+p)
W=ma+(2*a+2*lam*e)*(ma*c+(mb-s)*(2+p)/(s-a)+(2+p))
L=1-(2+u*h1*(1+3/(s-a))+u)*E
b=d(5.07)+h1*d(.0078)
F1=u*b+(u*h1*p-2*b+u)**2/(8*h1*p)+lam/(2*R)
cost=(d(.992)*u+d(1.028)*F1)/L
print([float(x)for x in [lam,B,r,W,L,F1,cost]])
assert tau*(c-c*c/4)>F(1,2)
assert tau/2+tau*tau/2/(1+tau)>tau-tau*tau/2
assert a<=(1-tau)*s and R**2*3*a>M(1-a/2)
assert (d(3.065)*3*mb)/g<h1
assert 2/R<u and M(F(1,4))<3*a and 4/(F(1,2)*F(7,2))<3
assert d(2.02)*(2+lam)<13 and d(1.028)*(2+3*lam)<13
assert L>d(.9915) and W<4 and B<d(5.07) and r<d(.0078)
assert 3*u/R**2+u+lam/R<d(11.41)
assert (1+p)*(2+p)/R**2<5
assert F1<d(12.4)
CC=(d(.992)*u+d(1.028)*d(12.4))/d(.9915)
assert CC<d(15)
print(float(CC))

assert g>d(.881) and 2-(2-tau)*tau>1 and 2-tau-tau*(2-tau)**2/4>1
assert 2*ma>0 and ma+2*a*(ma*d(1.065)+(mb-t)*M(t)/(t-a)+M(t))<4*g
assert h1*u<d(21.1)
print("PASS")

