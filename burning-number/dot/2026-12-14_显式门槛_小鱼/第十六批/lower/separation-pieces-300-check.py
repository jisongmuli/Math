"""Blockwise endpoint cap trimming, 300. Decimal strings and all certificate endpoints are exact."""
from fractions import Fraction as F
def q(x):return F(str(x))
e,Z,a,j,H,eta,ep=map(q,('.00030001','.00416','.853','.0038','.0062','.00385','.008'))
R=1-e;R1=R-a*Z;k=10**8
x=1/R;eta0=q(.0042)
assert 2*e+q(.0000007)<(1-a)*Z and 1-R1<eta and x-1+eta<eta0 and x<q(1.0004)
assert 2*a*Z<q(.008) and 235*(Z+q(.00008))<1-F(1,k)
assert (2*e-e*e)/R**2<q(2.001)*e
for h in (1+ep,2-ep):assert (h-1)*(1-h/2)>j
assert ep**2/((2+ep)*(2-ep)*R**2)+F(2,k)<q(.0000161)
d=(q(2.001)*e+q(.0000161))/Z
L=q(.258)
assert Z/(q(.02)-eta)+F(1,k)<L
def low_table(tab):
    for b,g,v,w,n,t in tab:
        assert 2*q(1.02)-(1-eta)-b<2*v and q(1.02)+b+g==2*w
        assert 2*H/g+q(.00008)<n
    assert sum(t for b,g,v,w,n,t in tab)==1
    for r in sorted({q(.509),q(.51),q(.99)}|{z for row in tab for z in row[2:4]}):
        for side in (0,1):
            if side and r!=q(.51):continue
            cont=r<q(.51) or r==q(.51) and not side
            m=sum(t*(1 if r<=v else (L if cont else Z/(2*r-1))+(n if r<=w else 0))
                  for b,g,v,w,n,t in tab)
            yield r,m
single=[tuple(map(q,(.61,.116,.217,.873,.108,1)))]
double=[tuple(map(q,z)) for z in [(.600,.11,.222,.865,.113,.78),(.820,.08,.112,.960,.156,.22)]]
for r,m in low_table(single):
    a0=R1-max(q(.509),r)
    assert a0>q(.487)*m
    # for b >= .925, indicator(r <= b) incurs at most .70*(R1-max(.925,r)).
    assert a0>q(.43)*m+(R1-max(q(.925),r))*q(.70)
    assert R1-q(.925)>q(.43)*Z/q(.85)+(R1-q(.925))*q(.70)
for r,m in low_table(double):assert R1-r>q(.88)*m
T1=[(129, 0),(257, 0),(384, 0),(512, 0),(639, 0),(767, 0),(894, 0),(1022, 0),(1149, 0),(1277, 0),(1405, 0),(1532, 0),(1511, 363),(1511, 642),(1518, 888),(1554, 1066),(1594, 1232),(1639, 1391),(1639, 1646),(1639, 1904),(1655, 2132),(1686, 2335),(1686, 2609),(1686, 2892),(1701, 3151),(1724, 3403),(1749, 3660),(1749, 3983),(1749, 4318),(1755, 4655),(1774, 4975),(1795, 5306),(1816, 5655),(1824, 6050),(1835, 6457),(1849, 6880),(1866, 7319),(1885, 7775),(1907, 8251),(1931, 8748),(1958, 9269),(1988, 9814),(2021, 10387),(2057, 10989),(2096, 11625),(2139, 12296),(2185, 13006),(2235, 13760),(2281, 14591),(2314, 15548),(2346, 16591),(2391, 17680),(2467, 18744),(2549, 19890),(2639, 21129),(2737, 22472),(2844, 23933),(2885, 25972),]
T2=[(87, 0),(172, 0),(257, 0),(293, 80),(300, 182),(309, 275),(318, 366),(325, 459),(327, 559),(330, 659),(334, 760),(338, 863),(339, 971),(341, 1080),(343, 1191),(345, 1304),(346, 1420),(347, 1539),(348, 1660),(349, 1783),(350, 1910),(350, 2040),(351, 2172),(352, 2307),(353, 2445),(353, 2587),(354, 2732),(354, 2880),(355, 3032),(355, 3187),(356, 3347),(356, 3510),(356, 3677),(357, 3849),(357, 4024),(357, 4205),(358, 4390),(358, 4580),(358, 4775),(358, 4975),(359, 5181),(359, 5393),(359, 5611),(359, 5835),(360, 6065),(360, 6303),(360, 6547),(360, 6799),(360, 7059),(361, 7326),(362, 7600),(364, 7883),(365, 8175),(367, 8476),(369, 8787),(372, 9109),(374, 9441),]
def endpoints(i,N,mmax,B,J):
    lo=F(i-1,N); hi=F(i,N); opts=[]
    for m in range(2,mmax+1):
        s=lo-(m-1)*eta0
        if s<=0:continue
        b=B-m*J/s
        if b<q(.925):continue
        assert b<R1 and b<B
        Hb=2*b-1; Bb=q(1.504)-b; Lb=1-b; zeta=2-2*b+ep
        assert 0<Lb<zeta<Bb<Hb<b
        assert 1-zeta==Hb-ep and 2-2*Bb==Hb-ep
        I=(m+1)*(Hb-Bb)+2*Bb-Lb-1
        assert I==(3*m+2)*b-q(2.504)*m-q(1.496)
        opts.append((I,8*b-q(7.0164)-hi))
    for h in {q(.98)}|{I for I,c in opts if I>=q(.98)}:
        yield h,max([0]+[c for I,c in opts if I>h])
def verify(T,N,mmax,B,J,beta,goal):
    assert len(T)<N and beta<=q(.984)
    pts=[]; slack=1; mass=0; cost=0
    for n,(r,t) in enumerate(T,1):
        if cost==beta:break
        rho,tau=F(r,10000),F(t,10000)
        pts.extend((h,c,F(n,N)) for h,c in endpoints(n,N,mmax,B,J))
        assert 0<=rho<1 and tau>=0
        slack=min(slack,min(rho*h+tau*c-z for h,c,z in pts))
        w=min(F(1,N),(beta-cost)*(1-rho))
        assert w>0
        mass+=w*(a-rho-tau*d)/(1-rho)
        cost+=w/(1-rho)
    print('beta',float(beta),'slack',float(slack),'bound',float(mass),'cost',float(cost))
    assert slack>q(.00009) and cost<=beta and mass>goal
verify(T1,80,10,R,j,q(.43),q(.297))
verify(T1,80,10,R,j,q(.88),q(.500))
assert (q(.345)-q(.297))*Z/q(.70)<q(.00030)
verify(T2,120,36,R1,q(.00030),q(.487),q(.373))
print('PASS')

N=q('.00008')
assert 2*N*Z<q('.0000007')
assert Z+N+F(1,k)<q('.004255') and 235*q('.004255')<1-F(1,k)
assert q('.0060')+2*N<=H
assert (3*36+2)-q('2.504')*36-q('1.496')<324
assert q('2.001')*e+q('.0000161')<Z
print("All block endpoint checks pass.")
