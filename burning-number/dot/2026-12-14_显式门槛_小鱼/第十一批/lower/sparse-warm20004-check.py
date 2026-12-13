"""Exact rational check for sparse-warm20004.md."""
from fractions import Fraction as F
def f(s):return F(str(s))
e=f(.00018);q=f(2.001)*e;r=f(.992);m=f(2.0363)
assert (1-(1-f(2.0005)*e)*r*r)/(1-r)<m
for u,delta,G,rows in [
(.020004,.282872,.6931,[
 (42,44,.670,.3319,.01950,0),(44,48,.671,.3297,.01892,0),
 (48,54,.673,.3263,.01794,0),(54,64,.687,.3113,.01802,1),
 (64,84.01,.694,.3020,.01712,1)]),
(.0196,.28,.686,[
 (54,64,.670,.3270,.01616,0),(64,78,.675,.3204,.01518,0),
 (78,108.01,.697,.297,.01576,1)])]:
    u,delta,G=map(f,(u,delta,G))
    assert delta*delta>=4*u and (u==f(.0196) or delta*delta>4*u)
    s=1-G/2
    assert s>f(2.25)*delta and G>=f(2.45)*delta
    for w,W,a,d,goal,star in rows:
        w,W,a,d,goal=map(f,(w,W,a,d,goal))
        E=q*W
        if not star:
            assert a>f(2.31)*delta+E and a+f(1.155)*delta<1
        else:
            assert a>E and (a-E)**2>F(11,2)*delta**2
            assert E<1 and (1-E)**2>F(47,4)*delta**2
            assert min(a+f(.725)*delta,1)>f(2.958)*delta
        assert 4*a>2*r and d<=2*(r-a)*(1-q)/m+(4*a-2*r)/W
        val=0
        for i in range(1,25):
            t=F(i,24)
            h=(G+E)/(2*s-min(a,t))
            x=d-(4+2*t)/w
            assert x>0
            g=x*x/(x+2*h*(d-2*s/w))
            val+=q*(2+2*t-F(1,24))/24/g
        print(float(u),float(w),float(val))
        assert val<goal
print("PASS")
