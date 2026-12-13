from beat import *
def law(a,e,typ):
    import math
    p=np.zeros(a.size)
    def mask(ls):return sum(1<<int(j) for j in ls)
    for perm in it.permutations(range(a.k)):
        z=np.asarray(perm)
        c=np.cumsum(2*z+1)
        x=c-z-.5
        if typ=='circ':
            for u in range(2*(a.N+1)):p[mask(z[(x*2+u)%(2*(a.N+1))<=2*e])]+=1
        if typ=='half':
            p[mask(z[x<=e+.5])]+=1
            p[mask(z[x<e+.5])]+=1
        if typ=='uniform':
            i=(c<e+.5).sum()
            d=(c[i]-e-.5)/(2*z[i]+1)
            p[mask(z[:i])]+=d
            p[mask(z[:i+1])]+=1-d
        if typ=='window':
            for i in range(a.k+1):
                j=mask(z[:i])
                if -a.mx[j]<=a.C[j]-e<=-a.mn[j]:p[j]+=1
        if typ=='window_w':
            for i in range(a.k+1):
                j=mask(z[:i])
                p[j]+=max(0,min(a.C[j]-e+a.mx[j]+1,-a.mn[j]-a.C[j]+e+1))
    return p
if __name__=="__main__":
    k=int(sys.argv[1]);a=make(k,k*(k-1));ls=sys.argv[2:] or ['half','uniform','window','window_w']
    for e in range(k-1,a.N//2+1):
        print(e,{t:round(float(evalp(a,e,law(a,e,t))),4) for t in ls},flush=True)

