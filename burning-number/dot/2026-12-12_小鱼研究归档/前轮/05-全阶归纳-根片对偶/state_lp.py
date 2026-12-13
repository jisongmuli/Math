from beat import *
def pairs(a,off=None):
    k=a.k; N=k*k
    for j in range((N+1)//2):
        m=a.C-j
        lo=np.maximum(a.mn,-off-1 if off is not None else -999)
        hi=np.minimum(a.mx,off+1 if off is not None else 999)
        I=np.where((1-m>lo)&(1-m<=hi))[0]
        yield j,I,1-m[I]
def maxcut(a,j,I,t):
    j2=a.N-j
    if j2>=len(a.F):return []
    z=(a.F[j][:,I].max(axis=0)<t)&(a.F[j2][:,a.size-1-I].max(axis=0)<1-t)
    return [(a.S[i],int(u)) for i,u in zip(I[z],t[z])]
def pay(a,off=None):
    U=np.vstack(a.F); e=np.repeat(np.arange(len(a.F)),[len(m) for m in a.F])
    m=list(pairs(a,off))
    cols=[];keys=[]
    for j,I,t in m:
        for s,u in zip(I,t):
            keys.append((j,s,u))
            cols.append(((U[:,s]>=u).astype(int)+(U[:,a.size-1-s]>=1-u))/(1+(2*j==a.N)))
    return U,e,keys,np.array(cols).T
def solvelp(a,off=None,known=False,verbose=False):
    U,e,keys,Q=pay(a,off)
    js,ss,ts=np.asarray(keys).T
    b=(np.arange((a.N+2)//2)[:,None]==js).astype(float)
    c=np.ones(len(b))
    co=np.zeros(len(keys))
    if known:
        co=np.abs(ts-.5)
    z=linprog(np.r_[co,1e5],A_ub=np.c_[Q,-np.ones(len(U))],b_ub=e,A_eq=np.c_[b,np.zeros(len(b))],b_eq=c,bounds=[(0,None)]*len(keys)+[(0,None)],method='highs')
    print('k',a.k,'off',off,'minmax',z.x[-1] if z.success else None,flush=True)
    if not z.success:return
    if verbose:
        print([f'{j}:{a.S[i]}({t})={round(float(w),3)}' for (j,i,t),w in zip(keys,z.x[:-1]) if w>1e-6])
        if z.x[-1]>1e-5:
            tree=list(it.chain.from_iterable(a.T))
            print('worst',[(round(float(-v/1e5),3),int(e[i]),tree[i]) for i,v in enumerate(z.ineqlin.marginals) if v< -1e-6])
if __name__=='__main__':
    k=int(sys.argv[1]);a=make(k,k*(k-1))
    if k<=6:a.grow(a.N-2)
    for j,I,t in pairs(a):
        if a.N-j<len(a.F):print(j,maxcut(a,j,I,t)[:7])
    for off in [0,1,None]:solvelp(a,off,True,True)

