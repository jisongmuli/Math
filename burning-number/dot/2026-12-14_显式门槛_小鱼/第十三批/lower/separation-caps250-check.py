"""Double cap trimming, 250D. Decimal strings and all certificate endpoints are exact."""
from fractions import Fraction as F
def q(x):return F(str(x))
e,Z,a,j,H,eta,ep=map(q,('.00025001','.003999','.87495','.00301','.00458','.00375','.0062'))
R=1-e;R1=R-a*Z;k=10**8
x=1/R;eta0=q(.0041)
assert 2*e<(1-a)*Z and 1-R1<eta and x-1+eta<eta0 and x<q(1.0003)
assert 2*a*Z<q(.008) and 250*Z<1-F(1,k)
assert (2*e-e*e)/R**2<q(2.001)*e
for h in (1+ep,2-ep):assert (h-1)*(1-h/2)>j
assert ep**2/((2+ep)*(2-ep)*R**2)+F(2,k)<q(.000010)
d=(q(2.001)*e+q(.000010))/Z
L=q(.247)
assert Z/(q(.02)-eta)+F(1,k)<L
def low_table(tab):
    for b,g,v,w,n,t in tab:
        assert 2*q(1.02)-(1-eta)-b<2*v and q(1.02)+b+g==2*w
        assert 2*H/g+F(1,k)<n
    assert sum(t for b,g,v,w,n,t in tab)==1
    for r in sorted({q(.506),q(.51),q(.99)}|{z for row in tab for z in row[2:4]}):
        for side in (0,1):
            if side and r!=q(.51):continue
            cont=r<q(.51) or r==q(.51) and not side
            m=sum(t*(1 if r<=v else (L if cont else Z/(2*r-1))+(n if r<=w else 0))
                  for b,g,v,w,n,t in tab)
            yield r,m
single=[tuple(map(q,(.68,.10,.182,.9,.092,1)))]
double=[tuple(map(q,z)) for z in [(.644,.107,.200,.8855,.086,.79),(.843,.061,.1005,.962,.151,.21)]]
for r,m in low_table(single):
    a0=R1-max(q(.506),r)
    assert a0>q(.49)*m
    # for b >= .925, indicator(r <= b) incurs at most .5*(R1-max(.925,r)).
    assert a0>q(.45)*m+(R1-max(q(.925),r))/2
    assert R1-q(.925)>q(.45)*Z/q(.85)+(R1-q(.925))/2
for r,m in low_table(double):assert R1-r>q(.88)*m
T1=[(172, 0),(342, 0),(512, 0),(682, 0),(852, 0),(1022, 0),(1192, 0),(1251, 257),(1254, 589),(1293, 821),(1345, 1022),(1345, 1323),(1365, 1589),(1405, 1824),(1405, 2142),(1414, 2454),(1414, 2795),(1427, 3127),(1449, 3456),(1449, 3846),(1456, 4242),(1476, 4634),(1476, 5091),(1479, 5568),(1497, 6043),(1518, 6543),(1540, 7072),(1564, 7635),(1590, 8236),(1617, 8879),(1645, 9572),(1674, 10319),(1704, 11130),(1734, 12012),(1765, 12977),(1796, 14037),(1828, 15207),(1881, 16432),(1953, 17730),(2033, 19158),(2123, 20736),(2162, 22775),(2272, 24777),(2402, 27016),(2524, 29704),]
T2=[(129, 0),(257, 0),(345, 71),(358, 224),(367, 369),(373, 517),(377, 668),(379, 826),(381, 987),(383, 1154),(384, 1325),(386, 1502),(387, 1684),(388, 1872),(389, 2066),(389, 2267),(390, 2475),(391, 2690),(394, 2910),(399, 3133),(405, 3363),(413, 3599),(422, 3843),(432, 4095),(442, 4356),(453, 4627),(464, 4908),(475, 5201),(486, 5506),(498, 5823),(510, 6155),(522, 6501),(534, 6863),(547, 7242),(559, 7640),(572, 8057),(584, 8496),(597, 8957),]
def endpoints(i,N,mmax,B,J):
    lo=F(i-1,N); hi=F(i,N); opts=[]
    for m in range(2,mmax+1):
        s=lo-(m-1)*eta0
        if s<=0:continue
        b=B-m*J/s
        if b<q(.925):continue
        assert b<R1 and b<B
        Hb=2*b-1; Bb=q(1.5031)-b; Lb=1-b; zeta=2-2*b+ep
        assert 0<Lb<zeta<Bb<Hb<b
        assert 1-zeta==Hb-ep and 2-2*Bb==Hb-ep
        I=(m+1)*(Hb-Bb)+2*Bb-Lb-1
        assert I==(3*m+2)*b-q(2.5031)*m-q(1.4969)
        opts.append((I,8*b-q(7.0127)-hi))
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
verify(T1,60,8,R,j,q(.45),q(.32898))
verify(T1,60,8,R,j,q(.88),q(.54528))
assert 2*(q(.386)-q(.327))*Z<q(.00049)
verify(T2,80,18,R1,q(.00049),q(.49),q(.38652))
print('PASS')
