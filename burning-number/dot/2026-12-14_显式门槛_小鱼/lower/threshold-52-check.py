from fractions import Fraction as F
from math import isqrt
for old in (True,False):
    K,alpha,A,B,C,D,e,eb,u,v=(5*10**12+1,'0.355','0.35499','0.1805','9.39',793804,'6.65882','0.000003','0.180107','9.38895') if old else (2*10**12+1,'0.378','0.37799','0.1876','8.334',534572,'6.29207','0.00000446','0.187511','8.33349')
    a,A,B,C,e,eb,u,v=map(F,(alpha,A,B,C,e,eb,u,v))
    assert D**2<=a*a*K<(D+1)**2
    assert (a-A)**2*K>1
    assert 1/a+B/A+C*a+F(1,isqrt(K))<e and e*e<K*eb*eb and 1-eb>F('.999985')
    t=F(20,D)
    assert F(21,2**20)<t
    err=(F('0.18')/F('.999985')+4*t) if old else (F('.1875')/F('.999985')*(1+t))
    balls=(1/F('.72')+8+2*t) if old else (F(4,3)+7+4*t)
    assert err<u<B and balls<v<C
    print(K,D,float(e),float(err),float(balls),'PASS')

