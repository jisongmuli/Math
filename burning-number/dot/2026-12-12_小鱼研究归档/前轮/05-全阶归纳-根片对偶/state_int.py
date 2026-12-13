from state_lp import *
from scipy.optimize import milp,Bounds,LinearConstraint
import scipy.sparse as sp
def solve(a,scheme):
    U,e,keys,Q=pay(a)
    js,ss,ts=np.asarray(keys).T
    b=(np.arange((a.N+2)//2)[:,None]==js).astype(float)
    c=np.ones(len(b)); w=np.sum(Q,axis=1)
    N=a.N+1
    ks=np.array([len(a.S[s]) for s in ss])
    co=abs(ts-.5)
    if scheme=='sparse':co=ks*100+co
    if scheme=='card':co=100*abs((js+.5)/a.k-ks)+co
    if scheme=='max':co=-co
    if scheme=='mid':co=np.abs((ss%2)-1)*100+co
    if scheme=='even':co=np.array([sum(1 for t in a.S[s] if t%2==1) for s in ss])*100+co
    if scheme=='inside':
        co=np.array([sum(abs(2*i-a.k+1) for i in a.S[s]) for s in ss])*100+co
    if scheme=='ends':
        co=-np.array([sum(abs(2*i-a.k+1) for i in a.S[s]) for s in ss])*100+co
    if scheme=='pluszero':
        co=np.array([len([i for i in a.S[s] if i and i<a.k-1]) for s in ss])*100+co
    z=milp(co,integrality=np.ones(len(co)),bounds=Bounds(0,1),constraints=[LinearConstraint(sp.csr_matrix(Q),-np.inf,e),LinearConstraint(sp.csr_matrix(b),c,c)],options={'time_limit':20})
    print(a.k,scheme,z.message[:20],flush=True)
    if z.x is not None:print(' '.join(f'{j}:{"".join(map(str,a.S[i]))}({t})' for (j,i,t),w in zip(keys,z.x) if w>.5),flush=True)
if __name__=='__main__':
    k=int(sys.argv[1]);a=make(k,k*(k-1))
    if k<=6:a.grow(a.N-2)
    for scheme in sys.argv[2:] or ['small','sparse','card','max','mid','even','inside','ends','pluszero']:solve(a,scheme)

