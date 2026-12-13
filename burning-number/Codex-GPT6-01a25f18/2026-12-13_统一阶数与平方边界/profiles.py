"""Profiles for all rooted trees, clipped only at the smallest exterior threshold."""
from cuts import *
from itertools import product
from pathlib import Path

def profiles(k,limit):
    l=1<<k
    lo=np.array([min(0,1-(l-1-s).bit_length())-1 for s in range(l)],dtype=np.int16)
    ini=np.array([s.bit_length()-1 for s in range(l)],dtype=np.int16)
    f=[None,ini.reshape(1,l)]
    yield 1,f[1]
    bits=np.array([(s,s^t,t) for s in range(l) for t in submasks(s)])
    start=np.nonzero(np.r_[True,np.diff(bits[:,0])>0])[0]
    for n in range(2,limit+1):
        acc=[]
        for i in range(1,n):
            for a in f[i]:
                x=a[bits[:,1]]
                y=f[n-i][:,bits[:,2]]-1
                z=np.where(x+y>=-1,np.maximum(x,y),np.minimum(x,y))
                acc.append(np.maximum(np.maximum.reduceat(z,start,axis=1),lo))
        mat=np.unique(np.vstack(acc),axis=0)
        # discard a profile only if all its promises are already made on a worse tree
        selected=np.empty_like(mat)
        p=0
        for a in mat[np.argsort(mat.sum(axis=1))]:
            if p and np.any(np.all(selected[:p]<=a,axis=1)):continue
            selected[p]=a
            p+=1
        f.append(selected[:p].copy())
        yield n,f[-1]
def allcuts(k,limit,refresh=False):
    name=Path(f'profiles{k}_{limit}.npz')
    if refresh or not name.exists():
        ff={}
        for i,f in profiles(k,limit):
            print(i,len(f),flush=True)
            ff[f'n{i}']=f
        np.savez_compressed(name,**ff)
    with np.load(name) as dat:
        p={n:dat[f'n{n}'] for n in range(1,limit+1)}
    return p
def solve(k,limit):
    cand=list(cuts(k))
    w=len(cand)//2
    sv,tv,cv=np.array(cand[:w]).T
    ff=allcuts(k,limit)
    mat=np.vstack(list(ff.values()))
    ns=np.repeat(np.arange(1,limit+1),[len(f) for f in ff.values()])
    A=(mat[:,sv]<tv).astype(float)+(mat[:,(1<<k)-1-sv]<-tv).astype(float)
    eq=np.array([(cv==n).astype(float)+(cv==k*k-n).astype(float) for n in range(k*k//2+1)])
    res=linprog([0]*w+[1], A_ub=np.c_[A,-np.ones(len(A))],b_ub=ns,A_eq=np.c_[eq,np.zeros(len(eq))],b_eq=np.ones(len(eq)))
    print('err',res.fun,len(ns))
    for i,v in enumerate(res.x[:w]):
        if v>1e-6:print(cand[i],round(v,5))
    if res.fun>1e-7:print('obstacles',[(ns[i],round(v,4)) for i,v in enumerate(res.ineqlin.marginals) if v<-1e-6][:20])
if __name__=='__main__':
    import sys
    for k in map(int,sys.argv[1:]):solve(k,k*k-1)
