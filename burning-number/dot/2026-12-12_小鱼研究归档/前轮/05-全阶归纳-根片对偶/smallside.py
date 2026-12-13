from beat import *
k=int(sys.argv[1]);d=int(sys.argv[2]) if len(sys.argv)>2 else (k-1)**2+k-1
a=make(k,d)
for e in range(a.N-d,min(a.N//2,2*k-1)+1):
    f=a.N-e
    print('e/f',e,f,'#',len(a.F[e]),len(a.F[f]))
    valid=(a.C>=e-a.mx+1)&(a.C<=e-a.mn)
    deficit=a.F[e]+a.C[None,:]-e
    mincr=(deficit.max(axis=0)<=0)&valid
    for h in [1,2,3,4,10]:
        ALLOW=np.array([len(w)<=h for w in a.S])
        p=mincr&ALLOW
        if not p.any(): continue
        rem=a.F[f][:,::-1][:,p]+a.F[e][:,p].max(axis=0)
        worst=rem.min(axis=1).max()
        cnt=np.sum(rem.min(axis=1)>=0)
        print('h',h,'t',len(rem.T),'w',worst,'fails',cnt,end=';')
        if worst<0:
            need=np.arange(len(rem))
            cols=np.arange(p.sum())
            sol=[]
            while len(need):
                good=np.argmax((rem[need]<0).sum(axis=0))
                c=np.where(p)[0][good]
                sol.append(''.join(map(str,a.S[c]))+':'+str(int(a.C[c]-e)))
                need=need[rem[need,good]>=0]
            print(sol,end='')
            break
        elif h==10: print(a.T[f][rem.min(axis=1).argmax()])
    print()
