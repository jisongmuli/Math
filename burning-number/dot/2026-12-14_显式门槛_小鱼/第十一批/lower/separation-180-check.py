"""Exact bounds on the separation grid, no optimization required."""
from fractions import Fraction as F
from math import factorial
def v(s):return [F(t) for t in s.split()]
Z,e,a,R,eta,beta,theta,h,B,H,wmax,J = v('.003999 .00018001 .9099 .999819 .00383 .94 .9925 .014 .394 .0032 .99 11.6')
rows = [
(700,136,55645),(700,186,18005),(795,91,9367),(855,31,5489),
(855,77,1864),(885,47,3372),(910,22,1495),(910,42,1870),
(925,27,1897),(925,41,205),(940,26,791)]
c=F(1,10**8)
assert 2*e<(1-a)*Z and 1-R+a*Z<eta and 1-e>R
assert Z/(h-eta)+c<B and 2*a*Z*F('.984')/(2*wmax-1)<F('.008')
assert R-2*a*Z>theta and (R-wmax)*(2*wmax-1)>theta*a*Z
assert R-F('.996')>theta*a*Z
assert sum(j for _,_,j in rows)==100000
v1=(1+h)/2
args=[]
for u,l,w in rows:
    u,l,w=F(u,1000),F(l,1000),F(w,100000)
    v0=(F('1.00384')-u)/2+h
    v2=(1+h+u+l)/2
    assert 1+2*h+eta-u<2*v0<v1 and v1<v2<=wmax
    args.append((v0,v2,w,2*H/l+c))
def W(r):
    return sum(w*(1 if r<=v0 else (N*(r<=v2)+(B if r<=v1 else Z/(2*r-1)))) for v0,v2,w,N in args)
for r in sorted({v1}|{x for v0,v2,w,N in args for x in (v0,v2)}):
    diff=F('.996')-r-beta*W(r)
    print(float(r),float(diff))
    assert diff>0
t=F('.612'); logmax=F('.9469')
assert sum(logmax**i/factorial(i) for i in range(12))>1/(1-t)
print(float(theta*logmax), float(theta*(t-(1-a)*logmax)), float(J*e/Z))
assert theta*logmax<beta and logmax<F('.984')
assert theta*(t-(1-a)*logmax)>J*e/Z
print('PASS')
