from cert import *
import math
k=int(sys.argv[1]); a=Rows(k)
d=int(sys.argv[2]) if len(sys.argv)>2 else (2*a.N+2)//3
a.grow(d)
for e in range(a.N-d,a.N//2+1):
    f=a.N-e
    de=(a.C-e)
    dist={}
    dist["alleq"]=np.ones(a.size)
    dist["exact"]=(de==0)|(de==1)
    dist["binom"]=np.array([(e/a.N)**len(s)*(f/a.N)**(k-len(s)) for s in a.S])
    dist["diffSafe"]=((a.C>=e-a.mx+1)&(a.C<=e-a.mn))
    dist["card"]=(np.array([len(s) for s in a.S])==round(k*e/a.N))
    dist["pos"]=np.maximum(1-abs(de-.5)/(k+1),0)
    print('e',e)
    for label,prob in dist.items():
        if sum(prob)==0: continue
        p=prob/sum(prob)
        s1=max(a.F[e]@p);s2=max(a.F[f]@p[::-1]);s=round(s1+s2,6)
        print(label,s,end='; ')
    print()
