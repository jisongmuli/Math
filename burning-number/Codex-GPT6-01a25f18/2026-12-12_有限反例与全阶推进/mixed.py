"""Companion to section 07. Variable and missing radii, plus payment for whole pieces."""
from random import Random
def bounds(H,D,P,ordered):
    u=(2*H+(0 if ordered else P)+D-1)//D
    v=(3*H+P+D-1)//D
    B=u+v
    return u,B,max(u,(B+3)//3)
def solve(h,labels,A,D,P,verify=True):
    n=len(h)
    H=max(h)
    k=len(labels)
    C=sum(2*r+1 for r in labels)
    eps=[r-A-D*i for i,r in enumerate(labels)]
    assert all(0<=v<=min(i,n-1-i) for i,v in enumerate(h))
    assert len(set(labels))==k and D>=1 and A>=0 and min(eps)>=0 and max(eps)<=P
    u,B,M=bounds(H,D,P,eps==sorted(eps))
    assert (not H or k>=11*M+B-u) and n+sum(h)<=C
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
        for r in labels:
            centers.append((r,min(n-1,pos+r)))
            pos+=2*r+1
    else:
        L=k-6*M
        low=list(labels[B:L])
        hold=low.pop() if len(low)%2 else None
        while low:
            m=u if len(low)>=4*u else len(low)//2
            for a,b in zip(low[:m],low[m:2*m]):
                x=stage([a,b],hold)
                hold=a+b-x
            low=low[2*m:]
        rows=[list(labels[L+i:k:M]) for i in range(M)]
        for i,r in enumerate(sorted(list(labels[:B])+[hold])):
            row=rows[i%M]
            row.remove(stage(row[:4],r))
        for row in rows:
            while len(row)>2:row.remove(stage(row[:2]))
        hold=None
        for i,row in enumerate(rows):
            a,b=row
            x=stage(row,hold,i+1==len(rows))
            hold=a+b-x
    assert pos>=n and C-pos<=sum(h)
    assert sorted(r for r,c in centers)==sorted(labels)
    if verify:
        # Rebuild coverage from centers, without reference to the cuts.
        best=[-n]*n
        for r,c in centers:best[c]=max(best[c],r)
        for j in range(1,n):best[j]=max(best[j],best[j-1]-1)
        for j in range(n-2,-1,-1):best[j]=max(best[j],best[j+1]-1)
        assert all(b>=v for b,v in zip(best,h))
    return centers,C-pos

def allocate(k,q,sizes):
    # Sizes >= 2*k-1 use a single label here. This requires the diameter bound.
    assert k>=17*q and len(sizes)<=q and min(sizes)>=12*q-4
    e=sorted(n//2 for n in sizes if n<2*k-1 and n%2==0)
    o=sorted(n//2 for n in sizes if n<2*k-1 and n%2==1)
    high=[n for n in sizes if n>=2*k-1]
    used=set()
    for a,s in zip(e,range(len(e)+len(o)-1,len(o)-1,-1)):
        r=a-1-s
        assert 2*s<=r<k and r>=2*q and not used.intersection((r,s))
        assert 2*(r+s)+2==2*a
        used.update((r,s))
    candidates=iter(range(2*q-1,q-1,-1))
    for a,t in zip(o,reversed(range(len(o)))):
        for s in candidates:
            r=a-1-s-t
            if r not in used:break
        else:raise ValueError("insufficient candidates")
        assert t<s<r<k and r>=2*q and not used.intersection((r,s,t))
        assert r>=max(s+t,2*s-t) and 2*(r+s+t)+3==2*a+1
        used.update((r,s,t))
    for n in high:
        r=next(x for x in range(k-q,k) if x not in used)
        assert 2*r+1<=n
        used.add(r)
    assert len(used)<=3*q and sum(2*r+1 for r in used)<=sum(sizes)
    return sorted(set(range(k))-used)
def test():
    rng=Random(17)
    count=0
    for q in range(1,33):
        k=317*q-125
        for _ in range(60):
            sizes=[rng.choice([12*q-4,12*q-3,2*k,2*k-2,2*k-3,rng.randrange(12*q-4,3*k)]) for i in range(q)]
            rs=allocate(k,q,sizes)
            assert len(rs)>=k-3*q
            count+=1
    print("PASS piece allocations",count)
    count=0
    for H in range(1,6):
        for D,P in [(1,0),(1,1),(1,6),(2,9),(3,2),(4,0),(15,1)]:
            for ordered in [False,True]:
                u,B,M=bounds(H,D,P,ordered)
                for delta in [0,1,2*u-1,2*u]:
                    K=11*M+B-u+delta
                    eps=[rng.randrange(P+1) for _ in range(K)]
                    if ordered:eps.sort()
                    rs=[2+D*i+v for i,v in enumerate(eps)]
                    if len(set(rs))<K:
                        rs=[2+D*i+(min(P,D-1) if i%2 else 0) for i in range(K)]
                    C=sum(2*r+1 for r in rs)
                    data={H:H}
                    n=C-H
                    for j in range(K):
                        a=rng.randrange(H+1,C//2)
                        if a in data:continue
                        data[a]=rng.randint(1,H)
                        n-=data[a]
                    h=[0]*n
                    for j,v in data.items():h[j]=v
                    assert sum(h)+n==C
                    solve(h,rs,2,D,P)
                    count+=1
    print("PASS perturbed radius lists",count)
if __name__=='__main__':test()
