from profiles import *
from scipy.optimize import milp, LinearConstraint, Bounds
def test(k,delta=0):
    N=k*k
    ff=allcuts(k,N-1)
    cand=list(cuts(k))
    print('k',k,'shared',delta)
    data=[]
    for a in range((N+delta+1)//2,(N+delta+1)):
        b=N+delta-a
        if min(a,b)<1 or a>=N:continue
        choice=[(s,t) for s,t,c in cand if c==a]
        left,right=np.array(choice).T
        A=ff[a][:,left]<right
        B=ff[b][:,((1<<k)-1)^left]<(-delta-right)
        # shared root requires P_A+P_B>=-1 for nonempty, same fit.
        test1=(~np.any(A,axis=0))&(~np.any(B,axis=0))
        if test1.any():data.append((a,'U',choice[np.argmax(test1)]));continue
        mats=[]
        for M in [A,B]:
            Z=np.unique(M,axis=0)
            mats.append(Z)
        p=len(choice)
        Aeq=np.r_[np.ones(p),[0,0]]
        Au=np.vstack([np.c_[Z,-np.tile(np.eye(2)[i],(len(Z),1))] for i,Z in enumerate(mats)])
        res=linprog(np.r_[np.zeros(p),[1,1]],A_ub=Au,b_ub=np.zeros(len(Au)),A_eq=[Aeq],b_eq=[1])
        data.append((a,round(res.fun,5), [(choice[j],round(float(v),3)) for j,v in enumerate(res.x[:p]) if v>1e-6]))
    for item in data:print(*item)
def integer(k):
    N=k*k
    cand=list(cuts(k))
    w=len(cand)//2
    sv,tv,cv=np.array(cand[:w]).T
    ff=allcuts(k,N-1)
    mat=np.vstack(list(ff.values()))
    ns=np.repeat(np.arange(1,N),[len(f) for f in ff.values()])
    A=(mat[:,sv]<tv).astype(float)+(mat[:,(1<<k)-1-sv]<-tv).astype(float)
    eq=np.array([(cv==n).astype(float)+(cv==N-n).astype(float) for n in range(N//2+1)])
    mult=2 if k%2==0 else 1
    eqv=np.ones(len(eq))*mult
    cost=np.sum(A,axis=0)
    res=milp(cost,integrality=np.ones(w),constraints=[LinearConstraint(A,ub=mult*ns),LinearConstraint(eq,eqv,eqv)],options=dict(time_limit=12))
    if res.x is None:print('MILP',res.message);return
    x=np.rint(res.x).astype(int)
    assert all(A@x<=mult*ns)
    assert all(eq@x==eqv)
    print('integer plan',k,[(a,[j for j in range(k) if s>>j&1],t,int(v)) for a,s,t,v in sorted((a,s,t,v) for (s,t,a),v in zip(cand,x) if v>.2)])
if __name__=='__main__':
    import sys
    for k in map(int,sys.argv[1:]):
        test(k);test(k,1);integer(k)
