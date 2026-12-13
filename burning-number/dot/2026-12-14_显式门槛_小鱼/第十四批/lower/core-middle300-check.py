# Exact check for core-middle300.md, based on the redteam-210 identities.
from fractions import Fraction as F
from math import isqrt
def d(v): return F(str(v))
def ds(*args): return tuple(d(x) for x in args)
def slow(y): return F(isqrt(int(y*10**70)),10**35)
def sup(y): return slow(y)+F(1,10**35)
e=d('0.000300')
k=10**8
R=1-e
u=d('2.002')*e
M=d('2.065')
m=lambda t:(1-t*t)/(R-t)
c=d('0.0249')
assert ((R**-2-1)*(k-2)+2/R**2)/(k-2-90)<u
assert m(1-c)<2 and 2*e/(c-e)<c
assert F(64,31)<M
U=d('.0292')
pc=3

def quad(f,x,y):
    A,C=f(x),f(y)
    B=4*f((x+y)/2)-A-C
    assert min(A,C)>=0 and (B>=0 or B*B<=4*A*C),(x,y,A,B,C)
def test(alpha,z,tags,v,D,goal,valid):
    lines={(F(0),F(0)),(v,F(0)),(F(1),F(-1))}
    coords={F(0),v,1-z-3*D/2}
    for y,s,w in tags:
        for r in (y,-y):
            lines.add((r,F(0)));coords.add(r)
            for t in [R,R-s]:
                for i in [-1,1]:
                    lines.add((r+i*t,F(0)))
                    lines.add((r+i*t,F(-i)))
                    coords.add(r+i*(t-z-D))
                    coords.add(r+i*(t-z-alpha))
    def value(x,h):
        ret=-min(h,1-x)
        for y,s,w in tags:
            for t in [R-abs(x-y),R-abs(x+y)]:
                full=min(s,max(t-h,F(0)))
                ret+=w*((h+D)*full-D*min(s,max(t,F(0))))
        return ret
    def mark(x):
        ret=goal-min(1-x,z+3*D/2)
        for y,s,w in tags:
            for t in [R-abs(x-y),R-abs(x+y)]:
                def L(a):return (max(F(0),a)**2-max(F(0),a-s)**2)/2
                ret+=w*(L(t-z-D)-L(t-z-alpha))
        return ret
    pivots=sorted((x,b) for x,b in lines if min(x,x+b*alpha)<=v and max(x,x+b*alpha)>=0)
    pieces=0
    for x,b in pivots:
        pts={F(0),alpha}
        for x1,b1 in pivots:
            if b1!=b:pts.add((x1-x)/(b-b1))
        pts=sorted(h for h in pts if 0<=h<=alpha and 0<=x+b*h<=v)
        for l,r in zip(pts,pts[1:]):
            quad(lambda h:value(x+b*h,h),l,r)
            pieces+=1
    if valid:
        pts=sorted(x for x in coords if 0<=x<=v)
        for a,b in zip(pts,pts[1:]):quad(mark,a,b)
    return pieces
shifts=[[0.1,0.1],[0.2,0.1],[0.35,0.1],[0.4,0.1],[0.45,0.1],[0.5,0.1],[0.35,0.35],[0.4,0.35],[0.45,0.35]]
rows=[[11.42,14,0.0295,0.353,0.3537,0.39467,0.148432,218,93,258,1252,0,0,0,2469,0,0],
      [11.88,14,0.0313,0.374,0.3747,0.41815,0.143168,231,633,0,1270,956,0,0,2121,0,0],
      [12.7,13,0.0369,0.405,0.4057,0.45281,0.133594,249,1521,884,385,1586,0,0,0,1697,0],
      [14.22,13,0.0397,0.436,0.4367,0.48747,0.120751,260,1913,1876,0,3267,329,0,0,0,864],
      [16.1,12,0.0459,0.458,0.4587,0.51206,0.10724,279,2201,2040,2559,0,2863,0,0,0,242],
      [17.22,12,0.0481,0.48,0.4807,0.53666,0,313,2584,2061,3165,0,1899,1219,0,0,0],
      [17.28,12,0.0521,0.52,0.5015,0.58138,0,380,3418,1993,3041,0,1305,2170,0,0,0],
      [17.35,12,0.0566,0.565,0.5015,0.63169,0,477,3797,1993,3048,0,1449,2052,0,0,0],
      [18.62,15,0.0717,0,0.5015,0,0,0,859,636,924,0,1810,1579,1339,0,0]]
for b,p,a,l,alpha,z,g,goal,*weights in rows:
    b,a,l,alpha,z,g=ds(b,a,l,alpha,z,g)
    goal=F(goal,1000);assert goal>=0
    assert len(weights)==len(shifts) and min(weights)>=0
    tags=[(d(y),d(t),F(w,1000)) for (y,t),w in zip(shifts,weights) if w]
    v=1-c-a
    Lm=2*b+d('.02')
    D=u*Lm
    rho=slow(U-2*e)
    assert Lm<90 and max(y for y,t,w in tags)<v
    assert rho>1-v and rho>2*e and D>4*e and alpha>4*D
    if l:
        assert z*z>=5*l*l/4 and 0<z<1 and (p-2)*a>l+2*e
    if g or (l and alpha>l+2*e):
        assert alpha>l+2*e
    else:
        for n,f in ([(p,a),(pc,alpha)] if not l else [(pc,alpha)]):
            assert n*f<2 and (n-1)*f-1>2*e/((n-2)*f/2-e)>0
    pcs=test(alpha,z,tags,v,D,goal,bool(l))
    Y=(1-rho)*(1 if l else 3)+2*goal
    for y,t,w in tags:
        Q=lambda x:max(F(0),x)**2-max(F(0),x-t)**2
        Y+=w*(4*e+6*D*t+Q(R-v+y)+Q(R-v-y))
    bound=4*e*rho+(1-v)**2+D*Y
    print('window',pcs,float(b),float(bound), 'margin',float(U-bound))
    assert bound<U
    h=1-32*e-a; W=1+a+c
    assert M>2 and a<d('.25') and p*D<1
    if g:
        r=1-z; lo=max(0,r-z);step=(r-lo)/8
        assert r*r/2>=g and 2*a+l<1-g and a<R-l/2
        for i in range(10):
            L=1+F(i,10); H=L+F(1,10);mid=(L+H)/2
            def Q(j,x):
                if j==1:return l*l/x
                if j==2:return 4/(4*R-x)-x
                return 0
            totals=[r*r/2,r*r/2]
            for j in range(8):
                x=lo+j*step;y=x+step
                def gain(typ,ell):
                    if typ==0:return 0
                    return z*step-(max(0,z-x)**2-max(0,z-y)**2)/2-step*(Q(typ,ell-x)+Q(typ,ell-y))/2
                typ=max([0,2,1],key=lambda k:gain(k,mid))
                for k,ell in enumerate([L,H]): totals[k]+=gain(typ,ell)
            assert totals[0]>=g*L and totals[1]>=g*H
        vals=[]
        for L in (b,Lm):
            B=p*u*L;A0=M-2+2*g;C=M-1+g+B-h
            assert C>0
            Dg=max((C+h)**2/4,A0*h/2+max(0,C+h-(A0+h)/2)**2/2,
                   C*(W+B)+max(0,A0-C+h)**2/8,
                   C*(W+B)+max(0,A0-C)*v)
            Z=g*L-B-u*L*(1+(b-2)/(b-6))-1-d('16.5')*e*L/R**2-Dg
            vals.append(Z)
            assert Z>d('.0025')
        print('gap',float(min(vals)))
    else:
        B=p*u*b
        J1=1+(M-2)*h/2+(M-1+B)**2/4+B
        J2=1+(M-h-1)*(W+B)+h*h/8+B*(1+W+B)
        qf=(3*u*(b-2)/(b-6)+max(J1,J2)/b+d('16.5')*e/R**2)/(1-2/b-p*u)
        assert qf<d('.10984')
        print('qf',float(qf))
    U=l*l/4
print("PASS")
