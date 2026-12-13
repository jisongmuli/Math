"""Exact bounds on the separation grid, no optimization required."""
from fractions import Fraction as F
from math import factorial
def v(s):return [F(t) for t in s.split()]
Z,e,a,R,eta,beta,theta,h,B,H,wmax,J = v('.003731 .00018001 .90349 .999819 .00356 .956 .993 .012 .4421 .0032 .993 10.8')
rows = [
(685,143,328454),(685,181,346937),(725,141,40786),(760,106,6329),
(760,134,29681),(790,104,31584),(815,79,27395),(835,59,23255),
(850,44,19005),(865,29,7105),(865,53,12451),(880,38,20126),
(892,26,18026),(892,44,1580),(902,34,14136),(912,24,16380),
(912,38,1169),(920,30,12133),(928,22,8252),(928,32,5525),
(934,26,10058),(940,20,1777),(940,28,8237),(946,22,4226),
(946,28,5393),]
c=F(1,10**8)
assert 2*e<(1-a)*Z and 1-R+a*Z<eta and 1-e>R
assert Z/(h-eta)+c<B and 2*a*Z*F('.984')/(2*wmax-1)<F('.008')
assert R-2*a*Z>theta and (R-wmax)*(2*wmax-1)>theta*a*Z
assert R-F('.9978')>theta*F('.531')*Z and F('.531')*F('.984')>J*e/Z
assert 268*Z<1-c
assert sum(j for _,_,j in rows)==1000000
v1=(1+h)/2
args=[]
for u,l,w in rows:
    u,l,w=F(u,1000),F(l,1000),F(w,1000000)
    v0=(F('1.00356')-u)/2+h
    v2=(1+h+u+l)/2
    assert 1+2*h+eta-u<=2*v0<v1 and v1<v2<=wmax
    assert B+2*H/l+c<1 and Z/(2*v1-1)<B
    args.append((v0,v2,w,2*H/l+c))
def W(r):
    return sum(w*(1 if r<=v0 else (N*(r<=v2)+(B if r<=v1 else Z/(2*r-1)))) for v0,v2,w,N in args)
for r in sorted({v1}|{x for v0,v2,w,N in args for x in (v0,v2)}):
    diff=F('.9978')-r-beta*W(r)
    print(float(r),float(diff))
    assert diff>F('.000004')
t=F('.618'); logmax=F('.9624')
assert sum(logmax**i/factorial(i) for i in range(12))>1/(1-t)
print(float(theta*logmax), float(theta*(t-(1-a)*logmax)), float(J*e/Z))
assert theta*logmax<beta and logmax<F('.984')
assert theta*(t-(1-a)*logmax)>F('.521442')>F('.521069')>J*e/Z
print('PASS')
