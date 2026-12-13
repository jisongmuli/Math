from cert import *
k=int(sys.argv[1]); a=Rows(k)
d=int(sys.argv[2]) if len(sys.argv)>2 else (2*a.N+2)//3
a.grow(d)
for e in range(a.N-d,a.N//2+1):
    f=a.N-e
    de=a.C-e
    safe=((a.C>=e-a.mx+1)&(a.C<=e-a.mn))
    exact=((de==0)|(de==1))
    m=np.array([len(s) for s in a.S])
    reg=(m>=e//k)&(m<=(e+k-1)//k)
    reg2=(m>=e//k)&(m<=k-f//k)
    def calc(z):
        if not z.any():return "*"
        vals= a.F[e][:,z].mean(axis=1).max()+a.F[f][:,::-1][:,z].mean(axis=1).max()
        return str(round(vals,3))+'('+str(int(sum(z)))+')'
    print('e',e,*[calc(z) for z in [reg&exact, reg&safe,reg,reg2&exact,reg2&safe,reg2]])
