# Rational verification of editor-trunc.md. All inequalities exact.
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
    ma=1+j/(1-a); mb=ma/R**2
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
e=d(.0001301);E=e+F(1,10**9);R=1-e;u=d(2.001)
assert 2/R<u
J=twig(.0113,2.10,2.20,.030,.825,1.065,.80)
twig(.00313,2.04,2.06,.0075,.90,1.016,.90)
twig(.001667,2.02,2.03,.0037,.90,1.008,.92)
passrow(.12,6,.214,.714,8,.232,92,12,.64,1.065,21.21,.137,75.8,.906,C0=86)
assert 86*E<d(.0113) and J*86*E<d(.028) 
passrow(.028,4,.276,.85,5,.682,19,4,.64,1.065,6.74,.055,21.2,.974,.328,1.016,24,4.10,wm=4)
assert 24*E<d(.00313)
passrow(.003123,3,.345,.959,3.34,.890,10.5,3,.654,1.03,4.614,.0122,12.3,.985,.090,1.008,12.8,4.05,.505,lcut=1.008,Jmul=24)
assert d(12.8)*E<d(.001667)
h=passrow(.001666,3,.342,.951,3.35,.926,9.96,3,.657,1.023,4.579,.0077,11.915,.986,.081,1.008,12.2,4.05,.503,Jmul=12.8)
assert h<21
print('PASS')

e=d(.00016); E=e+F(1,10**9); R=1-e; u=d(2.001)
assert 2/R<u
J=twig(.0144,2.12,2.24,.038,.825,1.08,.775)
twig(.0042,2.04,2.08,.0105,.90,1.022,.90)
twig(.00217,2.02,2.04,.0055,.90,1.012,.90)
passrow(.12,6,.214,.714,8,.232,92,12,.64,1.065,21.21,.138,76,.885,C0=89)
assert 89*E<d(.0144) and J*89*E<d(.035) 
passrow(.035,4,.282,.847,5,.628,20.6,4.1,.64,1.065,6.862,.070,24.2,.963,.52,1.022,26,4.12,wm=4)
assert 26*E<d(.0042)
passrow(.004161,3,.346,.963,3.35,.854,11,3.1,.653,1.032,4.632,.0162,12.8,.98,.136,1.012,13.5,4.06,.505,lcut=1.009,Jmul=26)
assert d(13.5)*E<d(.00217)
h=passrow(.002161,3,.344,.956,3.3,.914,10.2,3,.655,1.028,4.598,.01,12.25,.982,.110,1.012,12.7,4.06,.503,Jmul=13.5)
assert h<22
print('PASS')

