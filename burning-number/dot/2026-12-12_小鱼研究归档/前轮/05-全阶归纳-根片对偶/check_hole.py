from beat import *
k=7; a=make(7,30)
rs=[1,2,4,5,6]; slot=sum(1<<r for r in rs);N=a.C[slot]-1
bs=np.nonzero((np.arange(a.size)&slot)==np.arange(a.size))[0];rsb=bs^slot
for e in range(N-30,N//2+1):
 f=N-e
 X=a.F[e][:,bs];Y=a.F[f][:,rsb]
 xx,ix=np.unique(X,axis=0,return_index=True)
 yy,iy=np.unique(Y,axis=0,return_index=True)
 fail=[(i,j) for i,t in enumerate(xx) for j in np.where((yy+t).min(axis=1)>=0)[0]]
 print('e/f',e,f,'size',len(xx),len(yy),'bad',len(fail))
 for i,j in fail[:2]:
    print(a.T[e][ix[i]],a.T[f][iy[j]])
