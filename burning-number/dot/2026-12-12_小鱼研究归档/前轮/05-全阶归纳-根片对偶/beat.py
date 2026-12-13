from cert import *
import os,pickle
def make(k,d):
    fn='own_cache_%d_%d.pickle'%(k,d)
    if not os.path.isfile(fn):
        a=Rows(k)
        a.grow(d)
        with open(fn,'wb') as f:pickle.dump(a,f)
    else:
        with open(fn,'rb') as f:a=pickle.load(f)
    return a
def beat(a,e,num,den):
    k=a.k
    b=np.zeros(a.size,dtype=int)
    for i in range(den):
        m=sum(1<<z for z in range(k) if (i+num*(z+1))//den>(i+num*z)//den)
        b[m]+=1
    return b
def evalp(a,e,b,verbose=False):
    f=a.N-e
    x=a.F[e]@b; y=a.F[f][:,::-1]@b
    if verbose:
        print('law:',[(int(b[i]),a.S[i],int(a.C[i])) for i in b.nonzero()[0]])
        for v,j in [(e,x.argmax()),(f,y.argmax())]:
            slots=b.nonzero()[0] if v==e else b[::-1].nonzero()[0]
            print(v,'worst',a.T[v][j],a.F[v][j,slots].tolist(),'path',np.clip(v-a.C,a.mn,a.mx)[slots].tolist())
    return (x.max()+y.max())/b.sum()
if __name__=='__main__':
    k=int(sys.argv[1]);d=int(sys.argv[2]) if len(sys.argv)>2 else (2*(k*k-1)+2)//3
    a=make(k,d)
    for e in range(a.N-d,a.N//2+1):
        f=a.N-e
        val=[]
        for num,den in [(e,a.N),(2*e+1,2*(a.N+1)),(e+1,a.N+1),(e,a.N+1),(1,2),(e//k,k),((e+k-1)//k,k)]:
            p=beat(a,e,num,den)
            val.append(round(float(evalp(a,e,p)),3))
        print('e',e,val)
        if min(val)>=0 or abs(e-f)<=1:
            evalp(a,e,beat(a,e,1,2),True)
            if abs(e-f)>1:evalp(a,e,beat(a,e,e,a.N),True)
