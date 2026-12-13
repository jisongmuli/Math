from beat import *
def testset(rs,n=None):
    a=Rows(len(rs))
    a.__init__(max(rs)+1)
def subtable(k,rs):
    a=Rows(k)
    slot=sum(1<<r for r in rs)
    bs=np.nonzero((np.arange(a.size)&slot)==np.arange(a.size))[0]
    a.N=a.C[slot]-1
    a.mn=np.minimum(a.mn,0)
    return a,bs
def support(k,omit_zero=False):
    a=make(k,30)
    for j in range((k-1)//2,k):
        rs=[r for r in range(k) if r!=j and (r>0 or not omit_zero)]
        slot=sum(1<<r for r in rs)
        N=a.C[slot]-1; l=(N+1)//3;h=N//2
        print('rs',rs,'N',N)
        bs=np.nonzero((np.arange(a.size)&slot)==np.arange(a.size))[0];rsb=bs^slot
        for e in range(l,h+1):
            f=N-e
            if f>=len(a.F):print('skipped',e);continue
            X=a.F[e][:,bs];Y=a.F[f][:,rsb]
            n=len(bs)
            c=np.r_[np.zeros(n),1.,1.]
            A=np.block([[X,-np.ones((len(X),1)),np.zeros((len(X),1))],[Y,np.zeros((len(Y),1)),-np.ones((len(Y),1))]])
            ans=linprog(c,A_ub=A,b_ub=np.zeros(len(A)),A_eq=np.r_[np.ones(n),0.,0.][None,:],b_eq=[1.],bounds=[(0.,None)]*n+[(None,None)]*2,method='highs')
            print(e,round(float(ans.fun),3),end='; ')
        print()
if __name__=='__main__':
    k=int(sys.argv[1])
    support(k,False);support(k,True)

