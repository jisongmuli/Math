from beat import *
for k in range(3,8):
    a=make(k,k*(k-1))
    for e in range(k+(k%2),2*k-1,2):
        i=e//2; n=k*k-e
        r=a.F[n-1][:,a.size-1-(1<<(i-1))]
        s=a.F[n-1][:,a.size-1-(1<<i)]
        w=s.argmax()
        print(k,e,n,'s',i,'max f_s',s[w],'f_r',r[w],'max f_r',r.max(),a.T[n-1][w])
