from functools import cache
from itertools import combinations_with_replacement
def test(p,A):
    @cache
    def go(m,n,S):
        if not S:return True
        d=S[-1]
        for j in range(p):
            if not (m>>j)&1:continue
            feasible=n&( -1 <<max(0,j+d-A))
            if not feasible:break
            take=feasible&-feasible
            if go(m^(1<<j),n^take,S[:-1]):return True
        return False
    def patterns(left,slots,v,acc):
        if slots==0:
            yield acc;return
        for a in range(v,min(left//slots,p+A-1)+1):
            yield from patterns(left-a,slots-1,a,acc+(a,))
    bad=[];worst=[];count=0
    for P in patterns(p*A,p,0,()):
        if any(sum(P[-i:])>i*(p-i+A) for i in range(2,p)):continue
        count+=1
        if not go((1<<p)-1,(1<<p)-1,P):bad.append(P)
    print('p,A,count',p,A,count,'major fails',len(bad),'min sum example',min([(sum(v),v) for v in bad],default=None),flush=True)
for p in range(2,10):
    for a in range(2,5):test(p,a)


