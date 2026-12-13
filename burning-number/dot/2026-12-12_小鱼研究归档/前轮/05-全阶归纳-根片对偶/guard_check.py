from itertools import product
def att(M,T,B,a,h,x,y,sw=0):
   # S=2s, T=2t, B=2b
   lens=[a+x,M+1-x,h+y,T+1-y]
   if sw:
       S=M;M=T;T=S
   out=[]
   for i,j,k in product(range(4),repeat=3):
       v=lens.copy()
       if v[k]<a:continue
       v[k]-=a
       v[i]=max(0,v[i]-T-1)
       v[j]=max(0,v[j]-B-1)
       if v[0]+v[1]>M or v[2]+v[3]>M:continue
       extra=M-max(v[:2])-max(v[2:])-(B-h)
       out.append((extra,(i,j,k)))
   return sorted(out,reverse=True)
def cases(b=5,red=0):
   for s,t in product(range(b+1,2*b+4), repeat=2):
    if s==t:continue
    for a in range(2*b+1):
     for h in range(a,2*b+1):
      if s<2*b-(a+1)//2-red or t<2*b-(h+1)//2-red:continue
      if s<t and 2*t-2*s<=2*b-h:continue
      if t<s and h-a<2*s-2*t<=2*b-a:continue
      for x,y in product(range(1,s-a//2+1),range(1,t-h//2+1)):
       r=(2*s,2*t,2*b,a,h,x,y)
       yield r
if __name__=='__main__':
 import sys
 k=int(sys.argv[1]);red=int(sys.argv[2]) if len(sys.argv)>2 else 0;f=0
 for r in cases(k,red):
   a=att(*r,sw=r[0]<r[1])
   if not a or a[0][0]<0:
       b=att(*r,sw=r[0]>r[1])
       if f<12:print('fail',r,a[:1],b[:1])
       f+=1
 print('total fail',f)

from functools import lru_cache
from itertools import combinations
@lru_cache(None)
def cost(P,Q,ws):
    ans=max(P,Q)
    for a in product([0,1],repeat=len(ws)):
        p=max(0,P-sum(w for u,w in zip(a,ws) if u==0))
        q=max(0,Q-sum(w for u,w in zip(a,ws) if u==1))
        ans=min(ans,max(p,q))
        for j,w in enumerate(ws):
            if not w:continue
            left=max(0,P-sum(x for i,(u,x) in enumerate(zip(a,ws)) if u==0 and i!=j))
            right=max(0,Q-sum(x for i,(u,x) in enumerate(zip(a,ws)) if u==1 and i!=j))
            if left+right<=w-1:
                ans=min(ans,-w+max(left,right))
    return ans
def split(S,T,B,a,h,x,y):
    ws=[S+1,T+1,B+1,a]
    cand=[]
    for g in product([0,1],repeat=4):
        C=tuple(v for v,u in zip(ws,g) if not u)
        D=tuple(v for v,u in zip(ws,g) if u)
        # Cost using virtual continuous socket may overestimate true outward ability when receiver targets have D>2r. 
        u=cost(a+x,S+1-x,C)
        v=cost(h+y,T+1-y,D)
        cand.append((-1-u-v-B+h,g,u,v))
    return sorted(cand,reverse=True)

