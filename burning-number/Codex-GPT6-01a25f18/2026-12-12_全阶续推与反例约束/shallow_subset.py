"""Note 07, section 4. Adapted from the author's previous shallow.py.
Deleted radii must be strictly below 5H. Input H may exceed max(h)."""
def solve(h,k,H,removed,verify=True):
    n=len(h)
    assert max(h)<=H and all(r<5*H for r in removed)
    total=k*k-sum(2*r+1 for r in removed)
    assert all(0<=v<=min(i,n-1-i) for i,v in enumerate(h))
    assert k>=25*H and n+sum(h)<=total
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
        for i,r in enumerate([i for i in range(5*H) if i not in removed]+[hold]):
            row=rows[i%(2*H)]
            row.remove(stage(row[:4],r))
        for row in rows:
            while len(row)>2:row.remove(stage(row[:2]))
        hold=None
        for i,row in enumerate(rows):
            a,b=row
            x=stage(row,hold,i+1==len(rows))
            hold=a+b-x
    assert pos>=n and total-pos<=sum(h)
    assert sorted(r for r,c in centers)==[r for r in range(k) if r not in removed]
    if verify:
        # Rebuild coverage from centers, without reference to the cuts.
        best=[-n]*n
        for r,c in centers:best[c]=max(best[c],r)
        for j in range(1,n):best[j]=max(best[j],best[j-1]-1)
        for j in range(n-2,-1,-1):best[j]=max(best[j],best[j+1]-1)
        assert all(b>=v for b,v in zip(best,h))
    return centers,total-pos
