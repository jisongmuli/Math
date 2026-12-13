from beat import *
def test(a):
    k=a.k;bad=[];sc=[]
    for p in it.permutations(range(1,k)):
        perm=[0]+list(p)
        if perm[1]>perm[-1]:continue
        M=[0]*k
        vals=[]
        for t in range(1,k):
            M=[s|(1<<perm[(i+t-1)%k]) for i,s in enumerate(M)]
            Y=a.F[t*k-1][:,M].sum(axis=1).max()
            X=a.F[t*k][:,M].sum(axis=1).max()
            vals.append((int(Y),int(X)))
        gap=max(max(y+v,z+w) for (y,z),(w,v) in zip(vals,vals[::-1]))
        sc.append((gap,sum(y+z for y,z in vals),perm,vals))
    print(k,sorted(sc)[:4])
if __name__=='__main__':
    for k in range(3,8):test(make(k,k*(k-1)))

