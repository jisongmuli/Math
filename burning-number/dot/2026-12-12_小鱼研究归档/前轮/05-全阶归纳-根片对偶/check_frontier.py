"""Recompute the single-hole diagnostic from scratch.
Python 3.10+, NumPy. Run python -B check_frontier.py [largest_k=6].
No file reads beyond imported library code. k=7 has materially higher cost.
"""
import numpy as np
import sys
class Tables:
    def __init__(self,k):
        self.k=k
        self.n=1<<k
        self.mn=np.array([-s.bit_length() for s in range(self.n)],dtype=np.int16)
        self.mx=-self.mn[::-1]
        pairs=[(i,j^i) for j in range(self.n) for i in range(j+1) if (i&j)==i]
        self.left,self.right=np.asarray(pairs).T
        self.idx=np.flatnonzero(self.left==0)
        self.slots=[(r,np.flatnonzero(np.arange(self.n)&(1<<r))) for r in range(k)]
        self.F=[self.mn[None,:]]
        self.G=[None]
    @staticmethod
    def J(x,y):
        return np.where(x+y<0,np.minimum(x,y),np.maximum(x,y))
    def L(self,M):
        z=M+1
        for r,I in self.slots:
            z[:,I]=np.minimum(z[:,I],self.J(M[:,I-(1<<r)]+1,-r-1))
        return np.minimum(z,self.mx)
    def join(self,A,B):
        j=self.J(A[:,self.left],B[:,self.right])
        return np.minimum(self.mx,np.minimum.reduceat(j,self.idx,axis=1))
    def skyline(self,M):
        if len(M)<2:return M
        rows=dict.fromkeys(x.tobytes() for x in M)
        R=np.frombuffer(b''.join(rows),dtype=np.int16).reshape(-1,self.n)
        out=[]
        flags=[{} for j in range(self.n)]
        order=np.argsort(-np.ptp(R,axis=0))
        for i in np.argsort(-R.sum(axis=1)):
            mask=(1<<len(out))-1
            for j in order:
                mask &= flags[j].get(R[i,j],0)
                if not mask:break
            if mask:continue
            bit=1<<len(out)
            for j,x in enumerate(R[i]):
                for v in range(self.mn[j],x+1):flags[j][v]=flags[j].get(v,0)|bit
            out.append(i)
        return R[out]
    def grow(self,edge_count):
        for e in range(1,edge_count+1):
            M=self.skyline(self.L(self.F[-1]))
            self.G.append(M)
            for j in range(1,e//2+1):
                A,B=self.F[e-j],self.G[j]
                n=len(A)*len(B)
                for c in range(0,n,4000):
                    idx=np.arange(c,min(c+4000,n))
                    Q=self.join(A[idx//len(B)],B[idx%len(B)])
                    keep=np.ones(len(Q),dtype=bool)
                    for row in M[:8]:
                        keep &= ~np.all(Q<=row,axis=1)
                    if keep.any():
                        M=self.skyline(np.vstack([M,self.skyline(Q[keep])]))
            self.F.append(M)
    def check(self):
        k=self.k
        self.grow(k*(k-1)-1)
        for e in range(k,2*k-1):
            n=k*k-e
            slot=self.n-1-(1<<np.arange(e-k,k))
            z=self.F[n-1][:,slot]
            pairs=(z+z[:,::-1]).max(axis=0)
            total=z.sum(axis=1).max()
            middle=pairs[(len(slot)-1)//2]
            print('k=%d e=%d n=%d all-sum-max=%d central-pair-max=%d full-pairs='%(k,e,n,total,middle),pairs.tolist(),flush=True)
            assert middle<0 and total<0
if __name__=='__main__':
    assert __debug__
    for k in range(2,(int(sys.argv[1]) if len(sys.argv)>1 else 6)+1):Tables(k).check()

