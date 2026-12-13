"""Interval construction for k >= 25H. Standard library only.
solve(h,k) takes the list of maximum branch heights along a diameter.
Return value: list of (radius, center index in diameter order), and total loss.
"""
from random import Random
def solve(h,k,verify=True):
    n=len(h)
    H=max(h)
    assert all(0<=v<=min(i,n-1-i) for i,v in enumerate(h))
    assert k>=25*H and n+sum(h)<=k*k
    rollback={}
    for i,v in enumerate(h):
        for y in range(i-v+1,i+v+1):
            rollback[y]=max(rollback.get(y,0),y-i+v)
    pos=0
    centers=[]
    prev=None
    def stage(options,tail=None,finish=False):
        nonlocal pos,prev
        assert not finish or len(options)==2
        candidates=[]
        events=[]
        for x in options:
            order=[x]
            if tail is not None:order.append(tail)
            if finish:order.extend(y for y in options if y!=x)
            p=pos
            cuts=[]
            path=[]
            for t,r in enumerate(order):
                e=p+2*r+1
                path.append((r,min(n-1,p+r)))
                if finish and t==len(order)-1:
                    p=e
                else:
                    cuts.append(e)
                    p=max(p,e-rollback.get(e,0))
            events.extend(cuts)
            candidates.append((sum(2*r+1 for r in order)-(p-pos),x,p,path))
        if verify:
            if prev is not None:assert min(events)-prev>=2*H
            prev=max(events)
            cap=len(options)//2
            events.sort()
            assert all(a+2*H<=b for a,b in zip(events,events[cap:]))
        loss,chosen,pos,path=min(candidates)
        centers.extend(path)
        return chosen
    if H==0:
        for r in range(k):
            centers.append((r,min(n-1,pos+r)))
            pos+=2*r+1
    else:
        L=k-12*H
        low=list(range(5*H,L))
        hold=low.pop() if len(low)%2 else None
        while low:
            m=2*H if len(low)>=8*H else len(low)//2
            for a,b in zip(low[:m],low[m:2*m]):
                x=stage([a,b],hold)
                hold=a+b-x
            low=low[2*m:]
        rows=[list(range(L+i,k,2*H)) for i in range(2*H)]
        for i,r in enumerate(list(range(5*H))+[hold]):
            row=rows[i%(2*H)]
            row.remove(stage(row[:4],r))
        for row in rows:
            while len(row)>2:row.remove(stage(row[:2]))
        hold=None
        for i,row in enumerate(rows):
            a,b=row
            x=stage(row,hold,i+1==len(rows))
            hold=a+b-x
    assert pos>=n and k*k-pos<=sum(h)
    assert sorted(r for r,c in centers)==list(range(k))
    if verify:
        # Rebuild coverage from centers, without reference to the cuts.
        best=[-n]*n
        for r,c in centers:best[c]=max(best[c],r)
        for j in range(1,n):best[j]=max(best[j],best[j-1]-1)
        for j in range(n-2,-1,-1):best[j]=max(best[j],best[j+1]-1)
        assert all(b>=v for b,v in zip(best,h))
    return centers,k*k-pos
def test():
    rng=Random(121225)
    count=0
    for H in (1,2,3,5,8):
        for k in range(25*H,33*H+2):
            for mode in range(3):
                h=[0]*(k*k)
                n=len(h)
                h[H]=H
                n-=H
                # Dense, sparse or clustered, with exact N+sum h = k^2.
                for t in range(k*k if mode==0 else k*5):
                    if n<=6*H+1:break
                    if mode==2:
                        base=rng.randrange(1,k)
                        j=base*base+rng.randrange(-H,H+1)
                    else:j=rng.randrange(H+1,n-H)
                    if not H<j<n-2*H or h[j]:continue
                    v=rng.randint(1,H)
                    if any(h[n-v-H:n]):continue
                    h[j]=v
                    n-=v
                assert n+sum(h[:n])==k*k
                solve(h[:n],k)
                count+=1
        print('PASS H=%d, k=%d..%d'%(H,25*H,33*H+1))
    print('PASS',count,'height lists')
if __name__=='__main__':test()
