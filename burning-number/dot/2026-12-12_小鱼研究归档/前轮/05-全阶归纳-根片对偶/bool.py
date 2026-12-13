from beat import *
def assess(a,e,pr='no',top=False):
    f=a.N-e
    p=(a.C>=e-a.mx+1)&(a.C<=e-a.mn)
    x=a.F[e]+a.C[None,:]>e
    y=a.F[f][:,::-1]-a.C[None,:]+e+1>0
    if pr=='zero':p&=((a.C==e)|(a.C==e+1))
    xx=x[:,p];yy=y[:,p]
    x1=np.unpackbits(np.unique(np.packbits(xx,axis=1),axis=0),axis=1,count=xx.shape[1]).astype(float)
    y1=np.unpackbits(np.unique(np.packbits(yy,axis=1),axis=0),axis=1,count=yy.shape[1]).astype(float)
    n=p.sum()
    c=np.r_[np.zeros(n),1.,1.]
    A=np.block([[x1,-np.ones((len(x1),1)),np.zeros((len(x1),1))],[y1,np.zeros((len(y1),1)),-np.ones((len(y1),1))]])
    ans=linprog(c,A_ub=A,b_ub=np.zeros(len(A)),A_eq=np.r_[np.ones(n),0.,0.][None,:],b_eq=[1.],method='highs')
    out='P%d/%d'%(len(x1),len(y1)),round(float(ans.fun),3),round(float(xx.mean(axis=1).max()+yy.mean(axis=1).max()),2)
    pdesc=[(''.join(str(y) for y in a.S[i]),round(float(v),3)) for v,i in zip(ans.x[:-2],np.where(p)[0]) if v>1e-7]
    if top:print('é',e,pr,out,pdesc)
    return out,pdesc
if __name__=='__main__':
    k=int(sys.argv[1]); d=int(sys.argv[2]) if len(sys.argv)>2 else (2*(k*k-1)+2)//3
    a=make(k,d)
    for e in range(a.N-d,a.N//2+1):
        assess(a,e,'no',True); assess(a,e,'zero',True)
