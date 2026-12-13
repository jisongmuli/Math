from pathcost import *
import math
def flat(a):
    U=np.vstack(a.F); e=np.repeat(np.arange(len(a.F)), [len(m) for m in a.F]);return U,e
def path_lp(a,strict=True):
    U,e=flat(a)
    perms=[p for p in it.permutations(range(a.k)) if p[0]<p[-1]]
    atom={}
    for s,ls in enumerate(a.S):
        x=U[:,s]
        for i in ls:atom[s,i,-1]=(x>=-i)*.5+np.clip(x+i,0,i)
        for i in a.S[a.size-1-s]:atom[s,i,1]=(x>i)*.5+np.clip(x,0,i)
    def C(p):
        vals=-e*1.
        for q in [p,p[::-1]]:
            S=0
            for i in q:
                vals+=.5*atom[S,i,1]
                S|=1<<i
                vals+=.5*atom[S,i,-1]
        return vals
    payoff=np.array([C(p) for p in perms],dtype=np.float32)
    sol=linprog(np.r_[np.zeros(len(perms)),1],A_ub=np.c_[payoff.T,-np.ones(len(U))],b_ub=np.zeros(len(U)),A_eq=np.r_[np.ones(len(perms)),0][None],b_eq=[1.],bounds=[(0,None)]*len(perms)+[(None,None)],method='highs')
    print('k',a.k,sol.fun,'perms',[(round(float(v),3),p) for v,p in zip(sol.x[:-1],perms) if v>1e-6],flush=True)
    tree=list(it.chain.from_iterable(a.T))
    print('worst',[(round(float(-v),3),e[i],tree[i]) for i,v in enumerate(sol.ineqlin.marginals) if v<-1e-6],flush=True)
    print('pure',[(float(payoff[i].max()),perms[i]) for i in np.argsort(payoff.max(axis=1))[:5]])
for k in range(3,int(sys.argv[1])+1):
    a=make(k,k*(k-1))
    path_lp(a)

