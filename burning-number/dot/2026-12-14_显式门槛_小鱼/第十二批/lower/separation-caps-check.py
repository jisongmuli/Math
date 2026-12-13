"""Tail separation from cap trimming; all tests over exact rational data."""
from fractions import Fraction as F
def q(x): return F(str(x))
Z,e,a,j,H,eta,base,ep = map(q,('.003731','.00021001','.8874','.0028','.004','.00353','.98','.006'))
R=1-e; x=1/R; k=10**8
assert 2*e<(1-a)*Z and 1-R+a*Z<eta and x-1+eta<q(.0039) and x<q(1.0003)
assert 2*a*Z<q(.008) and 268*Z<1-F(1,k)
# One low grid, then high at .990. All support below .506 receives .49.
v0,v1,v2,cap=map(q,('.182','.510','.900','.990'))
assert 2*q(1.02)-(1-eta)-q(.68)<2*v0 and 1+q(.02)+q(.68)+q(.10)==2*v2
L=q(.227);N=q(.081)
assert Z/(q(.02)-eta)+F(1,k)<L and 2*H/q(.10)+F(1,k)<N
for r,c in [(q(.506),1),(v1,L+N),(v1,Z/(2*v1-1)+N),(v2,Z/(2*v2-1)+N),(cap,Z/(2*cap-1))]:
    assert R-a*Z-r>q(.49)*c
# Unselected components, (W) and a possible terminal packet.
assert (2*e-e*e)/R**2<q(2.001)*e
for h in [q(1.006),q(1.994)]:assert (h-1)*(1-h/2)>j
assert ep**2/((2+ep)*q(1.994)*R**2)+F(2,k)<q(.0000092)
d=(q(2.001)*e+q(.0000092))/Z
rows=[
(256,0),(511,0),(766,0),(1021,0),(1215,152),(1247,598),(1305,936),(1310,1369),(1360,1724),(1427,2067),(1503,2415),(1586,2778),(1672,3163),(1761,3574),(1853,4018),(1946,4500),(2040,5027),
]
def endpoints(i):
    lo=F(i-1,40); hi=F(i,40)
    options=[]
    for m in (2,3,4):
        x0=lo-(m-1)*q(.0039)
        if x0<=0:continue
        v=R-m*j/x0
        if v<q(.925):continue
        assert v<1-eta
        D=2*v-1; B=q(1.503)-v; b=1-v; t=2-2*v+ep
        assert 0<b<t<B<D<v
        assert 1-t==D-ep and 2-2*B==D-ep
        I=(m+1)*(D-B)+2*B-b-1
        assert I==(3*m+2)*v-q(2.503)*m-q(1.497)
        options.append((I,8*v-q(7.0123)-hi))
    for h in {base}|{I for I,c in options if I>=base}:
        yield h,max([0]+[c for I,c in options if I>h])
A=B=0; min_slack=None
for i,(r,t) in enumerate(rows,1):
    rho=F(r,10000); tau=F(t,10000)
    assert 0<=rho<1 and tau>=0
    for b in range(1,i+1):
        for h,c in endpoints(b):
            slack=rho*h+tau*c-F(b,40)
            assert slack>=0,(i,b,h,c,float(slack))
            min_slack=min(min_slack,slack) if min_slack is not None else slack
    z=F(1,40) if i<17 else F(9,400)
    A+=z*(a-rho-tau*d)/(1-rho);B+=z/(1-rho)
print(float(min_slack),float(A),float(B),float(d))
assert A>q(.356384) and B<q(.489047) and min_slack>q(.000013)

# Combined low area credit on [0,R]
R1=R-a*Z
a1,a2,L,N,N2=map(q,('.85','.15','.227','.081','.146'))
assert 2*q(1.02)-(1-eta)-q(.70)<2*q(.172)
assert 2*q(1.02)-(1-eta)-q(.87)<2*q(.087)
assert q(1.02)+q(.70)+q(.1)==2*q(.91)
assert q(1.02)+q(.87)+q(.055)==2*q(.9725)
assert 2*H/q(.055)+F(1,k)<N2
for r,z in [(q(.087),1),(q(.172),a1+a2*(L+N2)),(v1,L+a1*N+a2*N2),(v1,a1*N+a2*N2+Z/(2*v1-1)),(q(.91),a1*N+a2*N2+Z/q(.82)),(q(.9725),a2*N2+Z/q(.945)),(cap,Z/q(.98))]:
    print(float(r),float(R1-r-q(.905)*z))
    assert R1-r-q(.905)*z>q(.000232)
rows=[
(256,0),(511,0),(766,0),(1021,0),(1215,152),(1247,598),(1305,936),(1310,1369),(1360,1724),(1427,2067),(1503,2415),(1586,2778),(1672,3163),(1761,3574),(1853,4018),(1946,4500),(2040,5027),(2135,5607),(2230,6247),(2326,6960),(2423,7758),(2520,8658),(2618,9681),(2716,10856),(2814,12219),(2912,13819),(3011,15724),(3109,18031),(3208,20882),
]
A=B=0; min_slack=None
for i,(r,t) in enumerate(rows,1):
    rho=F(r,10000); tau=F(t,10000)
    assert 0<=rho<1 and tau>=0
    for b in range(1,i+1):
        for h,c in endpoints(b):
            slack=rho*h+tau*c-F(b,40)
            assert slack>=0,(i,b,h,c,float(slack))
            min_slack=min(min_slack,slack) if min_slack is not None else slack
    z=F(1,40)
    A+=z*(a-rho-tau*d)/(1-rho);B+=z/(1-rho)
print(float(min_slack),float(A),float(B),float(d))
assert A>q(.557510) and B<q(.902250) and min_slack>q(.000001)
print('PASS')
