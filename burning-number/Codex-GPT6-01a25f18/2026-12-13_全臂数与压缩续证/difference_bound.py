"""Integer cutoffs in notes 08 and 09. Any successful choice is sufficient."""
from arm_bound import threshold
def ok(k,A,u):
    a=A-1; j=((u+3)*a+1)//2; B=k+1-4*j; F=(A//2)**2
    if B<=0:return False
    if u==1 and B>2*a and 2*B*(B-2*a)**2>=a*a*F:return True
    return (u*u+u+2)*B*(B-(u+2)*a)>=a*F

def bound(k):
    A=threshold(k)[0]; param=0
    u=1
    while (u+3)*(A-1)*2<k+1:
        lo=1;hi=k
        while hi-lo>1:
            a=(lo+hi)//2
            if ok(k,a,u):lo=a
            else:hi=a
        if lo>A:
            A=lo;param=u
        u+=1
    j=((param+3)*(A-1)+1)//2;d=max(1,A-3);d+=(k-d)%2
    if param:assert ok(k,A,param)
    else:assert A==threshold(k)[0]
    return A,param,j,d,(k-d)//2

if __name__=='__main__':
    print('k, A, parameter (0 means 08), j, d lower, leaves upper')
    for k in [50,100,200,1000,10000,100000,10**6,10**9,10**12]:
        print(k,*bound(k))
