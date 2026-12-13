from grow import *
for k,t in [(7,42)]:
 a=make(k,t)
 for ii in range(1,a.size):
    S=a.S[ii];r=max(S);h=next((r0 for r0 in range(1,r+1) if r0 not in S),r+1)-1
    if 0 in S or 1 not in S:continue
    n=a.C[ii]
    if n>t+1:continue
    maxv=a.F[n-1][:,ii].max();ok=maxv<0
    mean=all(2*sum(S[:q])<=q*(S[q-1]+1) for q in range(1,len(S)+1))
    print(S,n,'yes' if ok else 'NO ', 'mean' if mean else 'notM', 'half' if r<=2*h+1 else '', '' if ok else a.T[n-1][np.argmax(a.F[n-1][:,ii])])
