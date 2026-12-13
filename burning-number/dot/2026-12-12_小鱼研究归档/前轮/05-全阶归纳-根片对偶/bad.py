from cert import *
k=int(sys.argv[1]); a=Rows(k)
d=int(sys.argv[2]) if len(sys.argv)>2 else (2*a.N+2)//3
a.grow(d)
for e in range(a.N-d,a.N//2+1):
    f=a.N-e
    de=(a.C-e)
    safe=np.where((a.C>=e-a.mx+1)&(a.C<=e-a.mn))[0]
    for j in [np.where((de==0)|(de==1))[0],safe]:
        print('e',e,'sets', [tuple(a.S[l]) for l in j])
        for v,front in [(e,a.F[e][:,j]+de[j]),(f,a.F[f][:,::-1][:,j]-de[j]+1)]:
            take=front.sum(axis=1).argmax()
            print(v,len(front),str(round(front[take].mean(),2)),a.T[v][take],front[take].tolist())
