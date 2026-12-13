from beat import *
k=int(sys.argv[1]); d=int(sys.argv[2]) if len(sys.argv)>2 else (2*(k*k-1)+2)//3
a=make(k,d)
for N in range(max(1,a.N-d),a.N//2+2):
    comp= a.N+1-N
    good=[]
    allg=[]
    for i in np.where(a.C==N)[0]:
        x=max(a.F[N-1][:,i]);y=max(a.F[comp-1][:,a.size-i-1])
        s=''.join(str(j) for j in a.S[i])
        allg.append('%s(%s,%s)'%(s,x,y))
        if x<0 and y<0:good.append(s)
    print(N,comp,good,*allg)
