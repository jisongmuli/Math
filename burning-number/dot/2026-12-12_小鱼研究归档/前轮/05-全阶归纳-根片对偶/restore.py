from zero import *
from transfer import describe
def bh(a,b,R,S,rootqty=0):
    # Only ask whether a root remainder can be paid by s=R and S.
    # If sum widths pay all exterior by paths separately, R on x can supply R.
    ww=[2*i+1 for i in S]
    # Assign to groups and compute minimum required height
    ans=-999
    for i in range(1<<len(S)):
        t=sum(y for j,y in enumerate(ww) if i>>j&1)
        u=max(0,a-t);v=max(0,b-(sum(ww)-t))
        if u+v<=2*R:ans=max(ans,min(R,2*R-max(u,v)))
    return ans
def calc(R):
    t=Probe(range(R)); t.mx[:]=R+1
    t.grow(R*R-1)
    for a in range(R+1,2*R+1):
        for b in range(2*R+1-a,a+1):
            delta=a+b-2*R-1;n=R*R-delta
            M=t.F[n-1]
            sc=np.array([bh(a,b,R,[i for i in t.rs if s>>i&1]) for s in range(t.n)])
            # if no x overlap may still be outside feasible if s covered partial branch and U pays supplementary
            req=M[:,::-1]-sc
            worst=req.min(axis=1).max()
            if worst>0:
                bad=M[req.min(axis=1)>0]
                print("R",R,"a,b,d",a,b,delta,"bad",len(bad),"worst",worst,'of',len(M),flush=True)
                for row in bad[:2]:
                    s=recover(t,n-1,row)
                    print(' ',describe(s),row[-1],row[t.n-1-(1<<np.arange(R))],flush=True)
if __name__=='__main__':
    for r in range(3,1+int(sys.argv[1])):calc(r)

