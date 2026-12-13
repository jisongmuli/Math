"""Independent integer minimization over monotone branch profiles. No solver needed."""
from functools import lru_cache
from itertools import product
import sys
def attempts(L,q):
    p=L-q
    s=L-2*q
    a=list(range(1,q+1))+[0]*s
    if s in (3,4):a[:4]=[4,3,2,1]
    if s==5 and q>=5:a[0],a[3]=a[3],a[0]
    b=list(range(1,q))+[0]*s+[q]
    return a,b
def testmin(L,q,a,h,lo=None,hi=None):
    p=L-q
    lo=lo or [0]*p
    hi=hi or [L-2]*p
    target=L+1-h
    # A label of weight w has to satisfy w>h if b_i reaches this threshold.
    req=[h+min(2*j-1,h) if j else h for j in a]
    # Work from the end. State is the minimum previous value and number of demands.
    dp={(0,0):0}
    for i in reversed(range(p)):
        nd={}
        for (b,c),v in dp.items():
            for m in {max(b,lo[i]),max(b,lo[i],req[i])}:
                if m>hi[i]:continue
                z=min(target,c+(m>=req[i]))
                if z+i<target:continue
                key=m,z
                nd[key]=min(nd.get(key,10**10),v+m)
        dp=nd
        if not dp:break
    return min((v for (b,c),v in dp.items() if c==target),default=10**10)
def row_ok(L,q,b,a):
    r=sorted([max((t+2)//2,t+2-2*j) if j else t+1 for t,j in zip(b,a)],reverse=True)
    return all(x<=L-i for i,x in enumerate(r))
def check(L,q):
    p=L-q
    s=L-2*q
    a,a2=attempts(L,q)
    B=L*(q+1)+q
    if (L,q)==(13,4):
        for b,u in [([10]*2+[7]*7,[1,3,2,4]+[0]*5),([11]*3+[6]*6,[1,2,4,3]+[0]*5)]:
            assert row_ok(L,q,b,u)
    for h in range(q+1,L+1):
        if testmin(L,q,a,h)>B:continue
        if (L,q)==(13,4) and h in (6,7):
            x=[11]*3+[6]*6 if h==6 else [10]*2+[7]*7
            # Exclude each coordinate of the stated exception in turn.
            for i in range(p):
                lo=[0]*p;lo[i]=x[i]+1
                hi=[L-2]*p;hi[i]=x[i]-1
                assert testmin(L,q,a,h,lo=lo)>B and testmin(L,q,a,h,hi=hi)>B
            continue
        assert h==q+1,(L,q,h)
        if q==1:
            # last branch can take low weight one, using high weight two
            lo=[2]*p
        else:
            assert s>=4
            lo=[2*q+2]*q+[q+1]*s
        hi=[L-2]*p
        for i in (q-1,p-1):
            hi=[L-2]*p;hi[i]=lo[i]-1
            assert testmin(L,q,a,h,hi=hi)>B,(L,q,h,i)
        for v in range(q+1,L+1):
            assert testmin(L,q,a2,v,lo=lo)>B,(L,q,h,v)
if __name__=="__main__":
    top=int(sys.argv[1]) if len(sys.argv)>1 else 32
    checked=0
    for L in range(13,top+1):
        for q in range(1,(L-1)//2+1):
            check(L,q)
            checked+=1
        print("k",L+1,"cumulative cases",checked,flush=True)
    print("PASS",checked)
