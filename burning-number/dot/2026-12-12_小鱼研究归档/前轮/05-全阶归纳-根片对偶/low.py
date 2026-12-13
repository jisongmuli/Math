from grow import *
for k in range(3,7):
    a=make(k,k*(k-1))
    a.__class__=Adv
    a.grow2(k*k-2)
    for j in range(0,k):
        n=k*k-2*j-1
        slot=a.size-1-(1<<j)
        z=a.F[n-1][:,slot]
        print('k',k,'omit',j,'n',n,'max',z.max(),'witness',a.T[n-1][np.argmax(z)])
