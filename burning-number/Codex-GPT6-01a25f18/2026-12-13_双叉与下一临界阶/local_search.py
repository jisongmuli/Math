"""Symbolic probe of the two-fork reductions. Failure of listed sufficient tests only."""
from z3 import *
from itertools import product
r,g,d,q,s,x,t,W,U,C,H,V,e=Ints('r g d q s x t W U C H V e')
vars0=[r,g,d,q,s,x,t,W,U,C,H,V,e]
def base(near):
    # U,B side height. C,z other side. H far side. W bridge width. V pure B width.
    iz,iw=(q,s) if near else (s,q)
    pz,pw=(r,q) if near else (q,r)
    S=Solver()
    S.add(r>=11, g>=1,g<=r-2,d>=1,s>=0,s<q,q<r,e>=0,e<=1,
          x>=0,t>=0,W>=0,V>=0,
          U>=1,U<=g+r+e, U+V>=g+r+e, C>=1,H>=1,
          C<=2*iz+1-x,U<=2*iz+1-x,U+C<=2*iz+2,H<=2*iw+1-t,
          x+t<=d-1,x+t+W>=d-1)
    for a in range(4):
        for b in range(a+1,5):
            if b==a+1:
                S.add(Or(s!=a,W!=2*a+1,W>=4))
    S.add(W!=2,V!=2,Or(W!=1,V!=1),Or(s!=0,And(W!=1,V!=1)))
    # 06/41.3-4
    p=r-2*s-W
    S.add(p>0,2*pz<HUGE(C,U)+g+p,2*pw<H+g+d+p,
          HUGE(C,U)+d+H>2*r,2*s+W<=2*g+1)
    return S,iz,iw

def HUGE(a,b):return If(a>b,a,b)
def mini(a,b):return If(a<b,a,b)
def M(a):
    if len(a)==1:return a[0]
    return HUGE(a[0],M(a[1:]))

def valid(rs,where,arms,dims,extra=0):
    # 0=z,1=w,2=y, group must include its anchor except if private on bare arm.
    dd=((0,d,g),(d,0,d+g),(g,d+g,0))
    anchors=[0,1,2,2]
    tests=[]
    reach=[[] for _ in range(3)]
    for i,rad in enumerate(rs):
        ids=[j for j,w in enumerate(where) if w==i]
        if not ids:continue
        for j in ids:
            tests.append(dims[j]<=2*rad)
            tests.append(arms[j]<=2*rad)
            for k in ids:
                if k<j:tests.append(arms[j]+arms[k]+dd[anchors[j]][anchors[k]]<=2*rad)
        for v in range(3):
            if v in [anchors[j] for j in ids]:
                reach[v].append(2*rad-M([arms[j]+dd[v][anchors[j]] for j in ids]))
    z,w,y=[M(a) if a else -1 for a in reach]
    tests.append(z+w+extra>=d-1)
    tests.append(z+y>=g-1)
    # Still need enough diameter if z simultaneously extends along both segments.
    tests.append(Or(z<0, w+extra>=d-1, y>=g-1, w+y+extra+2*rs[where[0]]>=d+g-2))
    return And(tests)
def strategies(iz,iw):
    # A, B tail labels or width left for bridge
    for qa in (0,1,2):
        for sa in (0,1,2):
            for wa,va in product(range(3),repeat=2):
                def total(i):
                    return sum(v for a,v in [(qa,2*q+1),(sa,2*s+1),(wa,W),(va,V)] if a==i)
                rem=[r+1-total(1),r+e-total(2)]
                rs=[r]+([] if qa else [q])+([] if sa else [s])
                for z,w in product(range(len(rs)),repeat=2):
                    if z==2 and iz is q:continue
                    for a,b in product(range(len(rs)),repeat=2):
                        # Zero-length prefix still includes y.
                        aa,bb=[HUGE(y,0) for y in rem]
                        yield (qa,sa,wa,va,z,w,a,b),valid(rs,[z,w,a,b],[C,H,aa,bb],[mini(2*iz,2*C),mini(2*iw+2,2*H),aa,bb],total(0) if False else (W if wa==0 else 0)+(V if va==0 else 0))
def test(near,add):
    S,iz,iw=base(near)
    S.add(add)
    allst=list(strategies(iz,iw))
    for label,c in allst:S.add(Not(c))
    print('strategies',len(allst),'near',near,flush=True)
    for guard in [g==1,3*g+3<=r,2*g<=r,g>=1]:
        S.push(); S.add(guard)
        out=S.check()
        print(guard,out,end=' ')
        if out==sat:print([S.model()[j] for j in vars0])
        else:print()
        S.pop()
if __name__=='__main__':
    for near in (True,False):test(near,r>=20)
