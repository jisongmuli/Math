"""Exact rational constants in redteam-bridge210.md."""
from fractions import Fraction as Q
from math import factorial

E,Z,a,T,ikr=map(Q,('.00021001','.003731','.8874','.992','1e-8'))
R=1-E
O=24*E
assert 2*E < (1-a)*Z and 2*Q('11.9')/Q('1.012') <= 24
assert 1-O > Q('.9949')
assert (Q('.977')/Q('1.012')-Q('11.70')*E/Z)*R > Q('.30678')
assert (Q('.004')+Q('2.001')*E)/(1-O-Q('.93')) < Q('.0681')
assert R*(Q('.93')-Q('1.012')*O/(1-O)) > Q('.92')
eta=E+a*Z
assert eta<Q('.00353') and R>Q('.99978')
assert Q('1.012')<2*(1-eta)
assert 2*Q('.9949')>1/R+Q('.97')
assert Q('.73')*R>Q('.725') and 2*a*Z*Q('.97')/Q('.45')<Q('.015')
assert 2*Z/(Q('.14')-eta)+ikr<Q('.0547')
assert Q('.008')/Q('.21')+ikr<Q('.0381')
assert Q('1.012')+Q('.21')+Q('.22')<Q('1.45')
assert Q('.30678')-(Q('.0681')+Q('.0547')+Q('.0381'))/2>Q('.225')
assert R-2*a*Z>T and (R-Q('.725'))*Q('.45')>T*a*Z
for row in [('0.5','0','.39','.942',1-a,'.45'),('1','.225','.565','.571','.45','1')]:
    m,b,z,L,lo,hi=map(Q,row)
    assert z*sum(L**n/factorial(n) for n in range(13))>1
    for d in (lo,hi):
        assert m*d-b==max(d-Q('.225'),d/2)
        ans=T*(a+Q('.03')*(1-a-d)-L*(m*d-b)+(m*z-b)*(d-z)/z)
        print('d =',float(d),'lower =',float(ans))
        assert ans > Q('.6739')
assert Q('11.9')*E/Z<Q('.66983')
assert 268*Z/(1-ikr)<Q('.999909')
print('PASS')

