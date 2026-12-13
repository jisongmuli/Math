from beat import *
import sys
class Adv(Rows):
 def grow2(self,e):
    n=self.N
    for i in range(len(self.F),e+1):
        v=self.extend(self.F[i-1]);u=['('+x+')' for x in self.T[i-1]]
        w,u=self.prune(v,u);self.G.append(w);self.U.append(u);allr=w;allt=u.copy()
        for j in range(1,i//2+1):
            a,b=self.F[i-j],self.G[j]
            s,t=self.T[i-j],self.U[j]
            for c in range(0,len(a)*len(b),5500):
                p=np.arange(c,min(c+5500,len(a)*len(b)))
                x,y=p//len(b),p%len(b)
                u=self.join(a[x],b[y])
                keep=~np.all(u<=self.mn,axis=1)
                if len(allr)>=1:
                    for row in allr[:min(8,len(allr))]:keep&=~np.all(u<=row,axis=1)
                if not keep.any(): continue
                v,t0=self.prune(u[keep],[(r,l) for r,l in zip(x[keep],y[keep])])
                allr,allt=self.prune(np.vstack([allr,v]),allt+['('+s[x0][1:-1]+t[y0][1:-1]+')' for x0,y0 in t0])
        self.F.append(allr);self.T.append(allt)
        print('E',i,len(allr),len(w),'comp',allr[:,self.size-1-(1<<np.arange(self.k))].sum(axis=1).max(),flush=True)
if __name__=='__main__':
    k=int(sys.argv[1]);d=int(sys.argv[2]);v=int(sys.argv[3])
    a=make(k,d);a.__class__=Adv
    a.grow2(v);a.__class__=Rows
    with open('own_cache_%d_%d.pickle'%(k,v),'wb') as f:pickle.dump(a,f)
