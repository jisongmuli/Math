from beat import *
for k,d in [(3,6),(4,12),(5,20),(6,30)]:
 a=make(k,d)
 for h in range(k):
    e=k*(k-1)-1-h
    f=a.F[e][:,a.size-1-(1<<np.arange(h,k))]
    bad=(f+f[:,::-1]).max(axis=1)
    if bad.max()>-2:
      j=bad.argmax();print(k,h,e,'max',bad[j],a.T[e][j],f[j].tolist(),'summax',f.sum(axis=1).max())
