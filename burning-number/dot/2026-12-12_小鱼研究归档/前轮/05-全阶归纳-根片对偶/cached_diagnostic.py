from beat import *
for k in range(2,8):
    if k==2:
        a=Rows(2);a.grow(2)
    else:a=make(k,k*(k-1))
    for e in range(k,2*k-1):
        n=k*k-e
        slot=a.size-1-(1<<np.arange(e-k,k))
        z=a.F[n-1][:,slot]
        print('k=%d e=%d n=%d all-sum-max=%d central-pair-max=%d full-pairs='%(k,e,n,z.sum(axis=1).max(),(z+z[:,::-1]).max(axis=0)[(len(slot)-1)//2]),(z+z[:,::-1]).max(axis=0).tolist())
