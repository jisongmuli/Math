from beat import *
k=int(sys.argv[1]); d=int(sys.argv[2]) if len(sys.argv)>2 else (2*(k*k-1)+2)//3
a=make(k,d)
def pairs(a,e,mode,limit=10):
    f=a.N-e;de=a.C-e
    pt=np.where(((de==0)|(de==1)) if mode==0 else ((a.C>=e-a.mx+1)&(a.C<=e-a.mn)))[0]
    dit=[]
    x=a.F[e][:,pt]+de[pt];y=a.F[f][:,::-1][:,pt]-de[pt]+1
    for i in range(len(pt)):
        z=(x[:,i,None]+x[:,i:]).max(axis=0)+(y[:,i,None]+y[:,i:]).max(axis=0)
        for j0 in np.where(z<2)[0]:
            p,q=pt[i],pt[i+j0]
            dit.append((int(z[j0]),''.join(map(str,a.S[p]))+'|'+''.join(map(str,a.S[q]))))
    print(e,len(dit),sorted(dit)[:limit])
for e in range(a.N-d,a.N//2+1):pairs(a,e,0);pairs(a,e,1,5)
