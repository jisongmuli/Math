import numpy as np
from time import perf_counter
from sys import argv
np.set_printoptions(precision=5,suppress=True)
k=int(argv[1]); M=1<<k; R=M-1; n=k*k
mx=np.array([s.bit_length()-1 for s in range(M)],dtype=np.int16)
cap=mx[::-1]+1
def meet(a,b):return np.where(a+b<0,np.minimum(a,b),np.maximum(a,b))
def branch(L):
    z=L+1;y=z.copy()
    for r in range(k):
        v=np.nonzero((np.arange(M)>>r)&1)[0]
        y[:,v]=np.minimum(y[:,v],meet(z[:,v^(1<<r)],-r-1))
    return np.minimum(y,cap)
def combine(A,B):
    out=np.empty((len(A),len(B),M),np.int16)
    for s in range(M):
        x=s;v=out[:,:,s];v.fill(cap[s])
        while True:
            np.minimum(v,meet(A[:,x,None],B[None,:,s^x]),out=v)
            if not x:break
            x=(x-1)&s
    return out.reshape(-1,M)
def prune(U,des):
    v=np.argsort(-U.sum(axis=1)); pool=U[v]; names=[des[i] for i in v]
    ok=np.ones(len(pool),bool); pick=[]
    for i,row in enumerate(pool):
        if not ok[i]: continue
        pick.append(i)
        ok[i+1:]&=np.any(pool[i+1:,:]>row,axis=1)
    return pool[pick],[names[i] for i in pick]
def trees(limit):
    U=[(-mx-1).reshape(1,M)];ts=[['.']]; B=[[]]; bs=[[]];time=perf_counter()
    for e in range(1,limit+1):
        v,h=prune(branch(U[-1]),['('+x+')' for x in ts[-1]])
        B.append(v);bs.append(h)
        targets=[(j,len(B[j])*len(U[e-j])) for j in range(1,1+e//2)]
        for j,_ in sorted(targets,key=lambda a:a[1]):
            for i in range(0,len(B[j]),max(1,20000//len(U[e-j]))):
                l=max(1,20000//len(U[e-j]))
                A=combine(B[j][i:i+l],U[e-j])
                vh=[x+y for x in bs[j][i:i+l] for y in ts[e-j]]
                v,h=prune(np.vstack((v,A)),h+vh)
        U.append(v);ts.append(h)
        if e%4==0 or e>=29:print("size",e,len(v),round(perf_counter()-time,2),flush=True)
    ranks=np.repeat(np.arange(len(U)),[len(v) for v in U])
    return np.vstack(U),ranks,sum(ts,[])
H=k-1; U,e,tmp=trees(k*H-1)
for s in range(1,k):
 m=H*H+s-1
 J=np.flatnonzero(e==m)
 sets=[(R^(1<<H),H)]+[(R^(1<<(H-d)),-d) for d in range(H)]
 ss,t=np.array(sets).T
 F=(U[J][:,ss]>=t)
 z=np.asarray(F.sum(axis=1))
 print('s',s,'worst',np.max(z),'failed',np.flatnonzero(F.sum(axis=0)),'fail frequency',np.sum(F,axis=0))
 for u,x in enumerate(F):
    if x[0] or x[s+1:].any() or z[u]>s: print('failure sample',np.flatnonzero(x).tolist(),tmp[J[u]]);break

