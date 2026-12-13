from beat import *
def path_cost(a,perm):
    w=[];S=0;l=0
    for i in perm:
         w.append((S,l,i))
         S|=1<<i;l=i
    w.append((S,l,0))
    return w
def cost(a,U,perm):
    # Center coinflip assigns to either side
    vals=np.zeros(len(U))
    for s,lo,hi in path_cost(a,perm):
        x=U[:,s]
        vals+=np.clip(x+lo,0,lo+hi)
        if s!=0:vals+=.5*(x>=-lo)
        if s!=a.size-1:vals+=.5*(x>hi)
    return vals
def avg(a,U):
    import math
    m=np.array([len(s) for s in a.S])
    out=np.zeros(len(U))
    for s,ls in enumerate(a.S):
        x=U[:,s];c=math.comb(a.k,len(ls));rs=a.S[a.size-1-s]
        if ls:
            for i in ls:out+=((x>=-i)*.5 + np.clip(x+i,0,i))/(len(ls)*c)
        if rs:
            for i in rs:out+=((x>i)*.5+np.clip(x,0,i))/(len(rs)*c)
    return out
if __name__=='__main__':
    k=int(sys.argv[1])
    a=make(k,k*(k-1))
    for e,U in enumerate(a.F):
        b=avg(a,U)
        print(e,round(float(b.max()-e),5),round(float(b.min()-e),5),a.T[e][b.argmax()] if b.max()>e+1e-6 else '-',flush=True)

