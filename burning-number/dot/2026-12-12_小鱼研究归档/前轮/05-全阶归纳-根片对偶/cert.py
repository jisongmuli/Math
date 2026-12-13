"""Complementary random assignment tests. Run python -B cert.py k [last_e]."""
import numpy as np
from scipy.optimize import linprog
import itertools as it
import sys
class Rows:
    def __init__(self,k,positive=False):
        self.k=k
        self.rs=list(range(int(positive),k))
        self.size=1<<len(self.rs)
        self.N=sum(2*r+1 for r in self.rs)-1
        self.masks=list(range(self.size))
        self.S=[[r for i,r in enumerate(self.rs) if j>>i&1] for j in self.masks]
        self.C=np.array([sum(2*r+1 for r in s) for s in self.S])
        self.mn=np.array([-max(s,default=-1)-1 for s in self.S],dtype=np.int16)
        self.mx=-self.mn[::-1]
        self.small=np.array([j for j in self.masks for i in self.masks if i&j==i])
        self.left=np.array([i for j in self.masks for i in self.masks if i&j==i])
        self.right=self.small^self.left
        self.idx=np.where(self.left==0)[0]
        self.pairs=[(r,np.array([m for m in self.masks if m>>i&1]),1<<i) for i,r in enumerate(self.rs)]
        self.F=[self.mn[None,:]]
        self.G=[[]]
        self.tr=['()']
        self.T=[self.tr]
        self.U=[[]]
    def extend(self,U):
        a=U+1
        z=a.copy()
        for r,m,i in self.pairs:
            x=a[:,m-i]
            z[:,m]=np.minimum(z[:,m],np.where(x<=r,np.minimum(x,-r-1),np.maximum(x,-r-1)))
        return np.minimum(z,self.mx)
    def join(self,a,b):
        x=a[:,self.left]
        y=b[:,self.right]
        z=np.where(x+y<0,np.minimum(x,y),np.maximum(x,y))
        return np.minimum(self.mx,np.minimum.reduceat(z,self.idx,axis=1))
    def prune(self,rows,T):
        d={u.tobytes():t for u,t in zip(rows,T)}
        R=np.frombuffer(b''.join(d),dtype=np.int16).reshape(-1,self.size)
        TT=list(d.values())
        out=[]
        flags=[{} for j in range(self.size)]
        fast=(len(R)<250)
        order=np.argsort(-np.ptp(R,axis=0))
        for i in np.argsort(-R.sum(axis=1)):
            if fast:
                if out and np.any(np.all(R[out]>=R[i],axis=1)):
                    continue
            else:
                mask=(1<<len(out))-1
                for j in order:
                    mask &= flags[j].get(R[i,j],0)
                    if not mask:break
                if mask:continue
                new=(1<<len(out))
                for j,x in enumerate(R[i]):
                    for v in range(self.mn[j],x+1):flags[j][v]=flags[j].get(v,0)|new
            out.append(i)
        return R[out],[TT[i] for i in out]
    def grow(self,e,cut=True):
        n=self.N
        for i in range(len(self.F),e+1):
            v=self.extend(self.F[i-1]); u=['('+x+')' for x in self.T[i-1]]
            w,u=self.prune(v,u);self.G.append(w);self.U.append(u);allr=[w];allt=u.copy()
            for j in range(1,i//2+1):
                a,b=self.F[i-j],self.G[j]
                s,t=self.T[i-j],self.U[j]
                if len(a)*len(b)>60000:raise MemoryError((i,j,len(a),len(b)))
                xs=np.repeat(np.arange(len(a)),len(b));ys=np.tile(np.arange(len(b)),len(a))
                allr.append(self.join(a[xs],b[ys]))
                allt+=['('+s[x][1:-1]+t[y][1:-1]+')' for x,y in zip(xs,ys)]
            v,t=self.prune(np.vstack(allr),allt)
            self.F.append(v);self.T.append(t)
            print('E',i,len(v),len(w),flush=True)
    def test(self,e,f=None,verbose=False,filterP=''):
        if f is None:f=self.N-e
        X,Y=self.F[e],self.F[f][:,::-1]
        S=np.ones(self.size,dtype=bool)
        if filterP=='safe': S=(self.C>=e-self.mx+1)&(self.C<=e-self.mn)
        if filterP=='exact':S=(self.C==e)|(self.C==e+1)
        if not S.any():return None
        n=S.sum()
        c=np.r_[np.zeros(n),1.,1.]
        a=np.block([[X[:,S],-np.ones((len(X),1)),np.zeros((len(X),1))],[Y[:,S],np.zeros((len(Y),1)),-np.ones((len(Y),1))]])
        ans=linprog(c,A_ub=a,b_ub=np.zeros(len(a)),A_eq=np.r_[np.ones(n),0.,0.][None,:],b_eq=[1.],bounds=[(0.,None)]*n+[(None,None)]*2,method='highs')
        if verbose:
            print(e,f,round(ans.fun,5),'p',[(round(v,5),self.S[i],self.C[i]) for v,i in zip(ans.x[:-2],np.where(S)[0]) if v>1e-7],flush=True)
            print('dual',[(round(-v,5),i,t) for v,(i,t) in zip(ans.ineqlin.marginals,[(e,t) for t in self.T[e]]+[(f,t) for t in self.T[f]]) if v< -1e-7])
        return ans
if __name__=='__main__':
    k=int(sys.argv[1]); a=Rows(k)
    d=int(sys.argv[2]) if len(sys.argv)>2 else (2*a.N+2)//3
    a.grow(d)
    for e in range(a.N-d,a.N//2+1):
        z=a.test(e,verbose=True)
        print('safe',a.test(e,filterP='safe').fun, 'exact',a.test(e,filterP='exact').fun)
