"""Exact endpoint proof for redteam-bridge300-pieces.md; all tests use rationals."""
from fractions import Fraction as F

def q(x):
    return F(str(x))

Z,e,a,Y,T,O,H,U = map(q,('.00416','.00030001','.854','.927','.9919','.00751','.006','.87'))
R,k=1-e,10**8
c=Y-a
assert c==1-Y
assert e+Y*Z<Z and e+Y*Z<q('.0042')
assert 2*e+2*e*e/R+q(".0000007")<(1-a)*Z and R-2*Y*Z>T
assert q('.9')>U/(q('.968')*R)
assert q('1.008')*O*q('.00075')/Z<q('.00140')
assert 1/(1-O)<q('1.008') and 1-O>q('.9924')
assert 235*q('.004255')/(1-F(1,k))<q('.999926')
assert q('.004255')-q('.00008')>Z
assert 2*q('.00008')*Y*Z<q('.0000007') and 4*q('.00008')<q('.0004')

rows="""590 612 946 1042 063 920
612 640 940 1054 085 935
640 690 930 1075 114 947
690 750 900 1095 164 960
750 800 880 1135 224 969
800 860 870 1165 284 974
860 900 880 1215 364 978
900 930 910 1255 434 981
930 1000 760 1295 304 982"""

# Lower and upper bounds on -log(x), by twice the odd arctanh series.
def logpair(x):
    assert 0<x<=1
    y=(1-x)/(1+x)
    n=14
    L=2*sum(y**(2*i+1)/(2*i+1) for i in range(n))
    return L,L+2*y**(2*n+1)/((2*n+1)*(1-y*y))

def lower(m,b,beta):
    l=max(c,b/m)
    assert b>=-m*c and l<=1
    # Tangency location selected by bisection; correctness independent of choice.
    i0,i1=0,100000
    while i1-i0>1:
        i=(i0+i1)//2
        x=F(i,100000)
        if x<l or m*(1-logpair(x)[0])-b/x<1-beta:
            i0=i
        else:
            i1=i
    x=max(l,F(i1,100000))
    L=logpair(x)[1]
    def val(z):
        assert m*z-b>=0
        return T*(Y-(1-beta)*(z+Y-1)-L*(m*z-b)+(m*x-b)*(z-x)/x)
    return min(val(l),val(1)),int(x*100000)

least=1
for n,line in enumerate(rows.splitlines(),1):
    u,v,L,B,g,beta=(F(int(s),1000) for s in line.split())
    r=u-q('.001')
    assert q('1.018')<2*r and q('1.008')<2*(1-q('.0042'))
    assert 2*q('.9924')>1/R+beta
    assert beta<=q('.983') and 0<L<1 and q('.59')<=u<=v<=1
    assert R*(L-q('1.008')*O/(1-O))>L-q('.01')
    assert q('1.008')+g+B-L+q('.01')<=2*r
    assert 2*(B-L+q('.01'))+g<=2*r
    assert 2*Y*Z*beta/(2*r-1)<(1-beta)/2
    assert (R-r)*(2*r-1)>T*Y*Z
    assert r<R*u
    sig,d,M,pi = 2,min(2*v-L,1),2-1/v,q('.00140')
    w=(H+q('.00075'))/(q('.992')-L)+2*H/g+q('.0004')
    C=(sig*q('.968')*R-M*w)/d
    A=(U+pi)/d
    G=M*Z/((B-1-q('.0042'))*d)
    lo=q('.500')
    hi=min(q('.86'),q('.9')*v)
    assert lo<=hi and C*lo-A>G*lo>0
    p=G*lo/(C*lo-A)
    triple=[lower(1,(C-G)*j-A-c,beta) for j in (lo,hi)]+[lower(p,-p*c,beta)]
    slack=min(triple[i][0]-j for i,j in enumerate((lo,hi,hi)))
    print(n,[z[1] for z in triple], [round(float(z[0]),9) for z in triple], 'slack',float(slack))
    assert slack>q('.0025')
    least=min(least,slack)
print('PASS',float(least))
