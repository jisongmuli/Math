"""Generate construction and finite phase certificates. Not needed for verification."""
from itertools import combinations_with_replacement
from pathlib import Path
import gzip,json
from boxes import solve,tests
from period import choices
from armsearch import solve as direct
def phase_ids(k,p,only):
    N=k*(k-p)
    labels={}
    for h,s,b,L,D in choices(k,p):
        if only is not None and b not in only:continue
        for x in range(D,-1,-1):
            for rev in (0,1):
                test=tuple((p-t,sum(1<<i for i in range(N)
                       if ((N-1-i if rev else i)+x-b)%L>2*t+4*s))
                       for t in range(p-(b+1)//2))
                labels[test]=(s,x,rev)
    return [labels[t] for t in tests(k,p,only)]

def build():
    cases={}
    for k in range(2,38):
        for p in range(1,min(k,8)):
            d=k-p
            if d==1 or (d==2 and p>=4) or (d>=3 and (d-2)*p>=d*(d-1)):continue
            q=p*(p+(1 if k%2==0 else -1))//2
            if p<=(k+1)//2 and q<=d-2+(k%2==0):continue
            N=k*d;name=str(k)+','+str(p)
            if (k,p) in [(4,2),(6,3),(7,4),(8,3)]:
                rows=[]
                for pts in combinations_with_replacement(range(N),p):
                    if pts>tuple(N-1-x for x in pts[::-1]):continue
                    for r in (0,N-1,N//2):
                        centers=direct(k,p,pts,r)
                        if centers is not None:break
                    assert centers is not None
                    rows.append([pts,centers])
                cases[name]=['cover',rows]
            else:
                pool=(2,4) if p==7 and k%2==0 else None
                evidence={}
                _,bad=solve(k,p,only=pool,trace=evidence)
                assert bad is None
                ids=phase_ids(k,p,pool)
                cases[name]=['phase',[[X,ids[x]] for X,x in evidence.items()]]
    blob=json.dumps(cases,separators=(',',':')).encode()
    Path(__file__).with_name('proofs.json.gz').write_bytes(gzip.compress(blob,mtime=0))
    print('parameter pairs:',len(cases),'uncompressed bytes:',len(blob))

if __name__=='__main__':build()
