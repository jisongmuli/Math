from math import factorial
from prefix import partial, submasks
def path(k):
    N=k*k
    ws=[sum(2*i+1 for i in range(k) if m>>i&1) for m in range(1<<k)]
    denom=factorial(k)
    err=[[0]*(n//2+1) for n in range(1,N+1)]
    for m in range((1<<k)-1):
        W=ws[m]
        coef=factorial(m.bit_count())*factorial(k-1-m.bit_count())
        # P for path x--o--y. At deficit: split any widths between endpoints.
        for j in range(k):
            if m>>j&1:continue
            u=m|1<<j; w=2*j+1
            for n in range(W+1,W+w+1):
                d=n-W
                for x in range((n-1)//2+1):
                    y=n-1-x
                    neg=1+min(max(x-ws[b],y-W+ws[b]) for b in submasks(m))
                    # max score obtained by a ball spanning root with some sum assigned to either side
                    r=u.bit_length()-1; priv=u^(1<<r)
                    pos=2*r-min(max(r,x-ws[b],y-ws[priv]+ws[b]) for b in submasks(priv))
                    err[n-1][x]+=coef*(partial(neg,pos,j)-d)
    print(k,max((v/denom,n,x) for n,row in enumerate(err,1) for x,v in enumerate(row)),max((v/denom,n,x) for n,row in enumerate(err[:N//2],1) for x,v in enumerate(row)),flush=True)
if __name__=='__main__':
    for k in range(2,9):path(k)
