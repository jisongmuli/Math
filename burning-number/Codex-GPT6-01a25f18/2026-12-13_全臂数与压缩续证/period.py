"""Arithmetic tests and constructive interval covers for marked backbones."""
def choices(k,p):
    d=k-p
    for s in range(d):
        h=d-s; b=p-d+2*s
        if 0<=b<=p:
            L=2*p+4*s; D=b*(p-b)
            yield h,s,b,L,D

def route(k,p):
    d=k-p
    if p==0 or d==1 or d==2 and p>=4 or d>=3 and (d-2)*p>=d*(d-1):return '33'
    if k%2==0 and 4*p<=k:return 'pair'
    if k%2 and 4*p<=k+3 and p-1<=2*(k-2*p+1)-4:return 'pair'
    if p*(p-(k%2))<=2*(k-p)-4:return 'thin'
    for h,s,b,L,D in choices(k,p):
        if D>=2*p-1:return 'shift'
    return None

def cuts(k,p):
    N=k*(k-p)
    for h,s,b,L,D in choices(k,p):
        for lead in range(D+1):
            for rev in (False,True):
                yield [(p-t, frozenset(i for i in range(N) if
                      ((N-1-i if rev else i)+lead-b)%L>2*t+4*s))
                    for t in range(p-(b+1)//2)]

def unmarked(k,p):
    """Search for a multiset of p positions on which every periodic test fails."""
    N=k*(k-p)
    tests=list(cuts(k,p))
    states=[tuple(tuple(i for i,(need,group) in enumerate(c) if z in group) for c in tests) for z in range(N)]
    # Each group is nested in the previous group in the same test.
    states=[tuple(len(q) for q in state) for state in states]
    candidates=sorted(set(states),key=sum,reverse=True)
    atlas=[]
    for a in candidates:
        if not any(all(x<=y for x,y in zip(a,b)) for b in atlas):atlas.append(a)
    def rec(avail,fail,rem,chosen):
        if not fail:return chosen
        if not rem:return False
        def score(j):
            t=fail[j]
            return sum(b[j]>min(q for q,x in enumerate(t) if x<=rem) for b in avail)
        j=min(fail,key=score)
        options=[b for b in avail if any(x<=rem for x in fail[j][:b[j]])]
        for b in options:
            f={};good=True
            for i,t in fail.items():
                w=tuple(x-int(q<b[i]) for q,x in enumerate(t))
                if min(w)<=0:continue
                if min(w)>=rem:
                    good=False;break
                f[i]=w
            if good:
                z=rec(avail,f,rem-1,chosen+[states.index(b)])
                if z:return z
            avail=[v for v in avail if v!=b]
        return False
    return len(atlas),rec(atlas,{j:tuple(i for i,m in c) for j,c in enumerate(tests)},p,[])

if __name__=='__main__':
    for k in range(2,33):
        for p in range(1,k):
            if route(k,p):continue
            print(k,p,unmarked(k,p),flush=True)
