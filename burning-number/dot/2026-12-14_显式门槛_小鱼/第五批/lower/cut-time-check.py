"""Exact arithmetic for cut-time.md; no enumeration of trees."""
from fractions import Fraction as Q

def g(i):
    return i + (240*(120-2*i)+3*(120-i)-1)//(3*(120-i))

for i in range(40,61):
    e,t=Q(i,120),Q(g(i),120)
    assert Q(1,3)<=e<=Q(1,2)
    assert e+2*(1-2*e)/(3*(1-e))<=t<=Q(2,3)
    assert (1-Q(3,2)*(t-e))*(1-e)<=e
    if i>40:
        assert g(i)<=g(i-1)
assert (g(40),g(60))==(80,60)
def table(max_n=450,max_h=8):
    F=[[Q(1)]*(max_n+1)]
    for h in range(1,max_h+1):
        H=[]
        def p(n):
            return F[-1][n] if n>=0 else Q(0)
        for n in range(max_n+1):
            direct=max(Q(1),Q(3,2)*p(n-60),2*p(n-80))
            adaptive=min(p(n-i-1)+p(n-g(i)) for i in range(40,60))
            f=max(direct,adaptive)
            if f>direct:
                assert n>=80
                assert all(f-p(n-g(i))<=p(n-i-1) for i in range(40,60))
            assert not H or H[-1]<=f
            H.append(f)
        F.append(H)
    return F

if __name__=='__main__':
    F=table()
    for h,n,v in [(1,60,Q(3,2)),(1,80,2),(2,132,3),(2,140,Q(7,2)),
                  (2,160,4),(4,272,13),(5,320,Q(43,2))]:
        assert F[h][n]==v
        print('PASS',h,n,v)
