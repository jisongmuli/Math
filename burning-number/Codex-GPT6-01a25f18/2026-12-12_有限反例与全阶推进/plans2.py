from signatures import *
def radii(q,n):
    s=min(q-2 if n<=2*q-2 else q-1,n//2,n-q+2)
    yield (s,)
    for a in range(min(q-1,s-1),-1,-1):
        b=n-q+1-a
        if 0<=b<=a:yield (a,b)
def types(q,d):
    for a in range(max(0,d-1),4):
        for e in range(2+a-d):
            f=1+a-d-e
            A=2+e; B=(4-a)//2+f
            yield (q-1-a//2,max(A,B),min(A,B),a,e,f)
@lru_cache(None)
def coarse(q,d):
    vals=list(types(q,d))
    R=max(v[0] for v in vals)
    A=max(v[1] for v in vals)
    B=max(v[2] for v in vals)
    ways=[(R,),(A,B)]
    if d>=1 and B>=2:ways.append((A,1,0))
    elif d>=-1 and B>=3:ways.append((A,2,1))
    return tuple(ways)
def assign(q,options):
    @lru_cache(None)
    def dfs(i,j):
        if i==len(options):return True
        left=q-len(j)-len(options)+i+1
        for w in options[i]:
            if len(w)>left:continue
            v=tuple(sorted(j+w,reverse=True))
            if all(r<=q-1-i for i,r in enumerate(v)) and dfs(i+1,v):return True
        return False
    res=dfs(0,())
    dfs.cache_clear()
    return res
def main(q):
    cnt=Counter()
    for x,ds,ns in states(q):
        opts=[coarse(q,d) for d in ds]+[list(radii(q,n)) for n in ns]
        if not assign(q,opts):
            if sum(cnt.values())<4:print('X',q,x,ds,ns)
            cnt[(x,len(ns),2*len(ds)+len(ns)-q)]+=1
    print('q',q,sum(cnt.values()),dict(cnt),flush=True)
if __name__=='__main__':
  for q in range(int(sys.argv[1]),int(sys.argv[2])+1):main(q)
