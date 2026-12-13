"""Transfer one radius unit to unique maximum: seek smallest rooted-tree obstruction."""
import numpy as np
import itertools as it
from check_frontier import Tables
class Test(Tables):
    def __init__(self,rs,j):
        self.rs=rs
        ts=list(rs);ts[-1]+=1;ts[j]-=1
        self.ts=tuple(sorted(ts))
        self.k=len(rs)
        self.h=1<<self.k
        self.n=2*self.h
        self.mn=np.array([-max([r for i,r in enumerate(w) if s>>i&1],default=-1)-1 for w in (self.rs,self.ts) for s in range(self.h)],dtype=np.int16)
        self.mx=(-self.mn.reshape(2,-1)[:,::-1]).reshape(-1)
        pairs=[(i+t,(m^i)+t) for t in (0,self.h) for m in range(self.h) for i in range(m+1) if (i&m)==i]
        self.left,self.right=np.asarray(pairs).T
        self.idx=np.flatnonzero(self.left%self.h==0)
        self.slots=[(r,np.flatnonzero(np.arange(self.h)&(1<<i))+t,1<<i) for t,w in [(0,self.rs),(self.h,self.ts)] for i,r in enumerate(w)]
        self.F=[self.mn[None,:]]
        self.G=[None]
    def L(self,M):
        z=M+1
        for r,I,s in self.slots:
            z[:,I]=np.minimum(z[:,I],self.J(M[:,I-s]+1,-r-1))
        return np.minimum(z,self.mx)
    def skyline(self,M):
        if len(M)<2:return M
        basis=np.r_[-np.ones(self.h,dtype=np.int16),np.ones(self.h,dtype=np.int16)]
        R=np.unique(M,axis=0)
        out=[]
        Q=R*basis
        for i in np.argsort(-Q.sum(axis=1)):
            if out and np.any(np.all(Q[out]>=Q[i],axis=1)):continue
            out.append(i)
        return R[out]
    def probe(self,e):
        for i in range(1,e+1):
            M=self.skyline(self.L(self.F[-1]))
            self.G.append(M)
            for j in range(1,i//2+1):
                A,B=self.F[i-j],self.G[j]
                if len(A)*len(B)>16000:return -i
                z=self.join(np.repeat(A,len(B),axis=0),np.tile(B,(len(A),1)))
                M=self.skyline(np.concatenate([M,z]))
            self.F.append(M)
            if np.any((M[:,self.h-1]<0)&(M[:,-1]>=0)):return i+1
        return None
if __name__=='__main__':
    import sys
    L=int(sys.argv[1]);M=int(sys.argv[2])
    for rs in it.combinations_with_replacement(range(M+1),L):
        for j in range(L-1):
            if rs[j]<1 or (j and rs[j]==rs[j-1]):continue
            t=Test(rs,j)
            n=sum(2*r+1 for r in rs)
            v=t.probe(n-1)
            print(rs,t.ts,n,v,flush=True)
            if v is not None and v>0:sys.exit(0)


def recover(t,v):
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
    M=t.F[v-1]
    return gen(M[(M[:,t.h-1]<0)&(M[:,-1]>=0)][0],v-1)
def tr(s):
    import networkx as nx
    T=nx.Graph();st=[]
    for c in s:
        if c=='(': 
            j=len(T);T.add_node(j)
            if st:T.add_edge(st[-1],j)
            st.append(j)
        else: st.pop()
    return T
def describe(s):
    import networkx as nx
    T=tr(s);S=[v for v in T if T.degree(v)!=2]
    return [(u,v,nx.shortest_path_length(T,u,v)) for u,v in it.combinations(S,2) if not set(S).intersection(nx.shortest_path(T,u,v)[1:-1])]

