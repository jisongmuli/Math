"""Exact rational checks for cut-flex.md, using the 396 input certificate."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
r = run_path(str(Path(__file__).with_name("threshold-harmonic-396-check.py")))
D,K,al,lam,z,H,a,B,tau,G,g = (r[k] for k in "D K al lam z h a B tau G g".split())
x=tuple(map(F,"1 .43484 .18159 .07312 .02868 .01116 .004885 .003026 .003587".split()))
# g is used twice by the base certificate; reconstruct Lambda directly.
Lam = lambda i: lam + 96 * G(min(4,i)) * r["W"]
alpha = [None] + [Lam(i-1) / (32 * G(i-1) * H[i-1]) for i in range(1,9)]
T = [None] + [F(7,6)]*4 + [F(3,2)]*3 + [F(3)]
rho = [F(0)] * 9
for i in range(7,-1,-1):
    rho[i] = alpha[i+1] * (T[i+1] + rho[i+1])
    assert alpha[i+1] * (x[i]+F(14,D)) < x[i+1]-z[i]
print("alpha",*[float(f) for f in alpha[1:]])
print("rho",*[float(f) for f in rho[:8]])
def table(S, h):
    N = len(S)
    prev = S
    for _ in range(h):
        cur = []
        for n in range(N):
            P = lambda u: prev[u] if u >= 0 else 0
            v = max(S[n], F(3,2)*P(n-60), 2*P(n-80),
                    min(P(n-i-1)+P(n-g[i]) for i in range(40,60)))
            cur.append(v)
            assert n == 0 or v >= cur[-2]
        prev = cur
    return prev
N=367
S = [None]*5
S[4] = [F(1)]*N
for i in range(3,-1,-1):
    P=table(S[i+1][:177],4)
    assert P[140] >= F(7,2)
    print("i, F_next(140), F_next(176):", i, P[140], P[176])
    A = [F(1)]*N
    for j in range(37):
        h=P[140+j]*F(2,7)
        for u in range(j,N):
            A[u]=max(A[u],min(h,1+(u-j)/(120*rho[i])))
    A=[F((v*10**8).__floor__(),10**8) for v in A]
    S[i]=A
    print("Smax",i,A[-1],float(A[-1]))
P=table(S[0],9)
assert P[366]==F("48.24266074")
print("initial F",P[330],P[366],float(P[366]))
mu=max(F(j,120)/P[329+j] for j in range(1,37))
start=F(330,120)+(1/P[366]+mu)/tau
assert mu==F(60000000,9554188673) and start<F("3.635525")
print("prepayment, initial cost",mu,float(mu),float(start))
dlt=F(0)
for i in range(8):
    excess = (S[i][-1]-1) * (x[i]+F(14,D)+dlt) if i<4 else F(0)
    dlt = alpha[i+1] * (dlt+excess)
    print("i+1, excess, dlt",i+1,float(excess),float(dlt))
assert dlt < F('.00016')
smax=x[8]+F('.00016')
assert z[7] > smax/2 + F(1,D)
assert F(8,128)*smax < F(7,D)
assert lam/16 > tau
assert (lam/16-tau)**2*K > (7*G(8)*smax**2*al**3)**2
balls=start+sum(T[i]*x[i] for i in range(1,9))+F(2*(14*8+2*7)+7,D)
C=F('4.5247')
print("actual coefficient of d",float(balls))
print("epsilon bound",float(B/F('.41498')+al*C+F(1,54000)))
assert balls<C
assert B/F('.41498')+al*C+F(1,54000)<F('3.865')
assert 4*B*C*K>210000**2
for k0,e0 in [(6_000_000_000,'.00004999'),(4_160_000_000,'.00005999'),(3_050_000_000,'.00006999')]:
    assert F('3.865')**2<k0*F(e0)**2
print("cut-flex PASS")
