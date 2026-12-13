"""Anchored zero versus positive table."""
from check_frontier import *
import itertools as it
class Probe(Tables):
    def __init__(self,rs):
        self.rs=tuple(rs); k=len(rs);self.k=k
        self.n=1<<k
        self.mn=np.array([-max([r for i,r in enumerate(rs) if s>>i&1],default=-1)-1 for s in range(self.n)],dtype=np.int16)
        self.mx=np.maximum(-self.mn[::-1],max(rs)+1)
        pairs=[(i,j^i) for j in range(self.n) for i in range(j+1) if (i&j)==i]
        self.left,self.right=np.asarray(pairs).T
        self.idx=np.flatnonzero(self.left==0)
        self.slots=[(r,np.flatnonzero(np.arange(self.n)&(1<<i)),1<<i) for i,r in enumerate(rs)]
        self.F=[self.mn[None,:]]
        self.G=[None]
        self.h=self.n
    def L(self,M):
        z=M+1
        for r,I,s in self.slots:
            z[:,I]=np.minimum(z[:,I],self.J(M[:,I-s]+1,-r-1))
        return np.minimum(z,self.mx)
    def check(self):
        n=sum(2*r+1 for r in self.rs)
        self.grow(n-1)
        M=self.F[-1]
        p=M[:,-1]+M[:,-2]
        return p.max(),M[:,-1].max(),M[:,-2].max(),M[p.argmax(),-2:].tolist()
def recover(t,l,M):
    def gen(M,l):
        if not l:return '()'
        X=t.L(t.F[l-1])
        q=np.where(np.all(X==M,axis=1))[0]
        if len(q):return '('+gen(t.F[l-1][q[0]],l-1)+')'
        for j in range(1,l//2+1):
            A,B=t.F[l-j],t.G[j]
            C=t.join(np.repeat(A,len(B),axis=0),np.tile(B,(len(A),1)))
            q=np.where(np.all(C==M,axis=1))[0]
            if len(q):return '('+gen(A[q[0]//len(B)],l-j)[1:-1]+gen(B[q[0]%len(B)],j)[1:-1]+')'
        raise ValueError(l,M)
    return gen(M,l)
if __name__=='__main__':
    for k in range(2,6):
        for a in it.combinations_with_replacement(range(1,6),k-1):
            r=(0,)+a
            if sum(r)>13:continue
            t=Probe(r)
            p,q,u,v=t.check()
            if p>=0 and q<0:
                from transfer import describe
                M=t.F[-1]
                s=recover(t,len(t.F)-1,M[(M[:,-1]+M[:,-2]).argmax()])
                print(r,int(p),int(q),int(u),v,describe(s),flush=True)
                break
        t=Probe(range(k));print('standard',k,t.check(),flush=True)

