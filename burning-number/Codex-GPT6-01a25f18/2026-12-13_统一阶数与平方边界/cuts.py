from prefix_lp import *
from functools import cache
def cuts(k):
    F=(1<<k)-1
    for s in range(F+1):
        c=sum(2*j+1 for j in range(k) if s>>j&1)
        for t in range(min(0,1-(F^s).bit_length()),max(1,s.bit_length())):
            yield s,t,c-t
def rows(k,limit,verbose=True):
    cand=list(cuts(k))
    ss=np.array([s for s,t,c in cand])
    tt=np.array([t for s,t,c in cand])
    sizes=np.array([c for s,t,c in cand])
    scores=[[s.bit_length()-1 for s in range(1<<k)]]
    seen=set()
    for n,ts in [(1,[()])]+[(i,None) for i in range(2,limit+1)]:
        if n==1: gen=grow(limit)
        else: _,ts=next(gen)
        alive=np.ones(len(cand),bool)
        for T in ts:
            sc=np.array([score(T,s) for s in range(1<<k)])
            failed=sc[ss]<tt
            alive &= ~failed
            f=failed.tobytes()
            if f not in seen:
                seen.add(f)
                yield n,T,failed
        if verbose: print(n,len(ts),sum(alive & (sizes==n)),[cand[i][:2] for i in np.where(alive & (sizes==n))[0]][:10],sum(alive),flush=True)
def calc(k,limit):
    cand=list(cuts(k))
    sym=np.array([cand.index(((1<<k)-1-s,-t,k*k-n)) for s,t,n in cand])
    assert all(sym==np.arange(len(cand))[::-1])
    dat=list(rows(k,limit))
    w=len(cand)//2
    # complementary choices equal weights
    A=np.array([f[:w].astype(float)+f[w:][::-1].astype(float) for n,t,f in dat])
    b=np.array([n for n,t,f in dat])
    eq=np.array([[int(c==n)+int(c==k*k-n) for s,t,c in cand[:w]] for n in range((k*k)//2+1)])
    res=linprog([0]*w+[1], A_ub=np.c_[A,-np.ones(len(A))],b_ub=b,A_eq=np.c_[eq,np.zeros(len(eq))],b_eq=np.ones(len(eq)))
    print('err',res.fun,len(dat))
    for i,v in enumerate(res.x[:w]):
        if v>1e-6:print(cand[i],round(v,5))
    if res.fun>0:print('obstacles',[(dat[i][:2],round(v,4)) for i,v in enumerate(res.ineqlin.marginals) if v<-1e-6][:12])
if __name__=='__main__':
    import sys
    calc(int(sys.argv[1]),int(sys.argv[2]))
