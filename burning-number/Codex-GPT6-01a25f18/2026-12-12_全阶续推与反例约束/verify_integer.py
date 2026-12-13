"""Reproduce the constructive parts of 04--07. Use integers throughout."""
from random import Random
from itertools import accumulate
import networkx as nx
rng=Random(12122026)

def jump(A,blocks,d=2,c=2):
    A=sorted(A)
    assert len(A)>=c and len(blocks)<=len(A)-c
    assert all(x>0 for x in A) and all(x+d<=y for x,y in zip(A,A[1:]))
    assert c==2 or A[0]>=d
    assert all(0<=v-u<d for u,v in blocks)
    def recurse(a,bl):
        s=sum(a)
        b=sorted(((max(l,1),min(r,s-1)) for l,r in bl if l<s and r>=1),key=lambda x:x[1])
        if not b:return a
        m=a[-1]; t=s-m
        if not any(l<=t<=r for l,r in b) or (b[-1][0]<=t<=b[-1][1] and not any(l<=t<=r for l,r in b[:-1])):
            res=recurse(a[:-1],b[:-1])+[m]
            for j,v in enumerate(list(accumulate(res))[:-1]):
                if b[-1][0]<=v<=b[-1][1]:
                    res[j],res[-1]=res[-1],res[j]
                    break
            return res
        for i,x in enumerate(a[:-1]):
            if not any(l<=v<=r for l,r in b for v in (t-x,s-x)):
                return recurse(a[:i]+a[i+1:-1],b)+[m,x]
        raise AssertionError('no admissible final pair')
    P=recurse(A,blocks)
    assert sorted(P)==A
    assert all(not any(l<=v<=r for l,r in blocks) for v in list(accumulate(P))[:-1])
    return P

def schedule(k,t,s,N,heights):
    m=k-t; H=sum(heights.values()); L=max(heights.values(),default=0)
    assert 2*m*m>=N+2*L and L<=m and H<=k*k-N
    for rev in [False,True]:
        needs=sorted(((N-1-i if rev else i)-h,-h) for i,h in heights.items() if h)
        if 2*sum(-v for a,v in needs if a-2*v+1<=m*m)>=H:break
    else:raise AssertionError()
    blocks=[]
    for a,v in needs:
        if len(blocks)-v>m-2:break
        blocks.extend((a+2*j+1,a+2*j+2) for j in range(-v))
    B=H-len(blocks)
    if B and (B>=(t+1)*s or 2*B+min(s,L+1)**2>k*k-N):return None
    low=jump(list(range(1,2*m,2)),blocks)[::-1]
    high=list(range(2*m+1,2*k,2))
    p=0;plan=[];first=None;switched=False
    left=set(needs)
    while p<N:
        want=switched and any(a==p and -v>=s for a,v in left)
        if want or not low:
            w=high.pop()
        else:
            w=low.pop()
        e=p+w
        plan.append((w,p))
        newly={(a,v) for a,v in left if a>=p and a-2*v+1<=e}
        left-=newly
        q=min([e]+[a for a,v in left if a<e])
        if q<e:
            if first is None:first=e
            switched=True
        p=q
    assert not left
    assert len(set(w for w,p in plan))==len(plan)
    assert all(any(p<=a and p+w>=a-2*v+1 for w,p in plan) for a,v in needs)
    return 'early' if first and first<m*m else 'late'

def walk_check(T,R):
    n=len(T);M=2*R+1
    v=next(iter(T))
    x=max(nx.single_source_shortest_path_length(T,v).items(),key=lambda q:q[1])[0]
    path=max(nx.single_source_shortest_path(T,x).values(),key=len)
    if len(path)<=M:return 0
    def one(P):
        bal=set(nx.single_source_shortest_path_length(T,P[-1-R],cutoff=R))
        targets=set(T)-bal
        routes=nx.single_source_shortest_path(T,P[0])
        remain=set().union(*(routes[u] for u in targets))
        length=2*(len(remain)-1)-max(len(routes[u])-1 for u in remain)+1
        return length
    assert min(one(path),one(path[::-1]))<=n-M
    return 1

def packet_assign(sizes):
    p=len(sizes); e=sum(n%2==0 for n in sizes)
    used=set(); big=set(); skip=0
    for parity in (0,1):
        batch=sorted((n for n in sizes if n%2==parity),reverse=True)
        for j,n in enumerate(batch):
            while True:
                low=[j] if parity==0 else ([e+j,p+j+skip] if p>1 else [])
                B=sum(2*r+1 for r in low)
                R=(n-B-1)//2
                if R not in big:break
                assert parity==1 and p>1
                skip+=1
                assert skip<=e
            assert B+2*R+1==n and n<=3*R+2
            if p>1:assert R>=3*p and B<=6*p-2
            for r in [R]+low:
                assert r not in used
                used.add(r)
            big.add(R)
    return used

if __name__=='__main__':
    for i in range(5000):
        c=rng.choice([1,2]);d=rng.randrange(1,8);n=rng.randrange(max(2,c),34)
        A=[rng.randrange(d if c==1 else 1,d+4)]
        for _ in range(n-1):A.append(A[-1]+rng.randrange(d,d+6))
        F=[]
        for _ in range(n-c):
            u=rng.randrange(1,sum(A))
            F.append((u,u+rng.randrange(d)))
        if len(F)>=2 and i%2:
            q=sum(A)-A[-1]
            F[-2:]=[(q,q+d-1),(q+1,q+d)]
        jump(A,F,d,c)
    print('04: 5000 interval and jump tests passed')
    counts={'early':0,'late':0}
    for k,t,s in [(60,9,4),(100,14,5),(180,20,7)]:
        for it in range(150):
            L=rng.randrange(1,k//4+1)
            H=rng.randrange(k-t-1,k+k//4)
            n=k*k-H
            heights={}; h=H
            while h:
                x=rng.randrange(L,n-L)
                if x in heights:continue
                y=min(h,rng.randint(1,L))
                heights[x]=y;h-=y
            case=schedule(k,t,s,n,heights)
            if case:counts[case]+=1
    assert min(counts.values())>0
    print('05: admissible schedules checked,',counts)
    count=trials=0
    for n in range(2,15):
        for T in nx.nonisomorphic_trees(n):
            R=(n-2+2)//3
            count+=walk_check(T,R);trials+=1
    print('06:',trials,'unlabelled trees through 14 vertices;',count,'nontrivial walk checks')
    for p in range(1,81):
        a=3 if p==1 else 18*p-7
        for n in [a,a+1,a+2]:
            packet_assign([n]*p)
        packet_assign([rng.randrange(a,4*a) for _ in range(p)])
    print('07: 320 packet assignments, including repeated and mixed sizes, passed')
