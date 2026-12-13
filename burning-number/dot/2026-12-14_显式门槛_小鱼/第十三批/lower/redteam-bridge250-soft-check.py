from fractions import Fraction as Q
from math import factorial
def q(v):return Q(str(v))
E,Z,a,R,H,O,eta,k=map(q,('.00025001','.003999','.8749','.99974999','.0047','.006','.0038',10**8))
assert 2*E < (1-a)*Z and E+a*Z<eta and 12*E<q(.751)*Z
assert 21*E<O and q(11.8)*E<q(.74)*Z
assert R*(q(.885)-q(1.012)*O/(1-O))>q(.878)
assert 2*q(.994)>1/R+q(.964)
assert R*q(.70)>q(.695)
assert q(1.012)+q(.148)+q(1.105)-q(.878)<q(1.39)
assert 2*a*Z*q(.964)/q(.39)<q(.018)
c=q(1.75)*q(.974)*(1-E)-q(.76)*((H+q(2.001)*E)/q(.109)+2*H/q(.148)+2/k)
assert c>q(1.615) and q(.76)*Z/(q(.105)-eta)<q(.031)
assert q(.031)*q(.54)/(q(1.615)*q(.54)-q(.74))<q(.13)
assert R-2*a*Z>q(.992) and (R-q(.695))*q(.39)>q(.992)*a*Z
for row in [(.54,1,.11536,.49,.714,.584),(.751,1,.449584,.72,.329,.755),(.751,.13,0,.485,.724,.809)]:
    j,m,b,z,L,goal=map(q,row)
    if m==1:assert b==q(1.584)*j-q(.74)
    assert z*sum(L**n/factorial(n) for n in range(13))>1
    for d in (max(1-a,b/m),Q(1)):
        val=q(.992)*(a+q(.036)*(1-a-d)-L*(m*d-b)+(m*z-b)*(d-z)/z)
        assert val>goal>j
        print("j,m,d,lower:",*(float(v) for v in (j,m,d,val)))
assert 250*Z/(1-1/k)<q(.999751)
print("PASS")

