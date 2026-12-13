from beat import *
a=make(7,42)
for h in range(1,4):
    for hi in range(1<<(h+1)):
        S=list(range(h))+[h+i for i in range(h+1) if hi>>i&1]
        slot=sum(1<<i for i in S)
        n=a.C[slot]
        if n>43:print(S,n,'no data');continue
        col=a.F[n-1][:,slot]
        print(S,n,int(col.max()),'good' if col.max()<0 else a.T[n-1][np.argmax(col)])
