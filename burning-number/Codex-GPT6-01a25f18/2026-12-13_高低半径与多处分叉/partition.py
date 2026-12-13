"""Exact partition of a tree into q blocks with sizes >= lower
and a vertex in each block having all branches smaller than k.
Vertices must be 0,...,n-1. The return value is a tuple of cut edges,
or None if no such disjoint connected partition exists.
"""
def partition(n,edges,k,lower,q=None):
    if q is None:q=k//2
    if min(n,k,lower,q)<1:raise ValueError("positive parameters required")
    if n<q*lower:return None
    adj=[[] for _ in range(n)]
    edges=list(edges)
    if len(edges)!=n-1:raise ValueError("tree required")
    for u,v in edges:
        adj[u].append(v)
        adj[v].append(u)
    parent=[-1]*n
    order=[0]
    for u in order:
        for v in adj[u]:
            if v==parent[u]:continue
            if v==0 or parent[v]!=-1:raise ValueError("cycle")
            order.append(v)
            parent[v]=u
    if len(order)!=n:raise ValueError("disconnected")
    dp={}
    def keep(table,done,size,ceiling,cuts):
        if done>=q or size>ceiling:return
        old=table.get((done,size))
        if old is None or old[0]<ceiling:
            table[done,size]=(ceiling,cuts)
    for u in reversed(order):
        states={(0,1):(n,())}
        for v in adj[u]:
            if parent[v]!=u:continue
            other=dp.pop(v)
            nxt={}
            for (i,a),(capA,cutsA) in states.items():
                for (j,b),(capB,cutsB) in other.items():
                    if i+j>=q:continue
                    cuts=cutsA+cutsB
                    if b>=lower:
                        keep(nxt,i+j+1,a,capA,cuts+((u,v),))
                    merged=min(capA,capB,b+k-1 if b>=k else n)
                    keep(nxt,i+j,a+b,merged,cuts)
            states=nxt
        dp[u]=states
    for (i,a),(_,cuts) in dp[0].items():
        if i==q-1 and a>=lower:return cuts
    return None


def example(k,lower,arms):
    # Each item is a list of arm lengths, with a separate root for each list.
    edges=[]
    n=0
    for lengths in arms:
        c=n
        n+=1
        if c:edges.append((0,c))
        for length in lengths:
            x=c
            for _ in range(length):
                edges.append((x,n))
                x=n
                n+=1
    ans=partition(n,edges,k,lower)
    if ans is not None:
        # Check the cut set directly by trying all vertices in each block.
        adj=[[] for _ in range(n)]
        for x,y in edges:
            if (x,y) in ans or (y,x) in ans:continue
            adj[x].append(y)
            adj[y].append(x)
        def piece(x,blocked=-1):
            seen={x}
            todo=[x]
            for v in todo:
                for u in adj[v]:
                    if u!=blocked and u not in seen:
                        seen.add(u)
                        todo.append(u)
            return seen
        left=set(range(n))
        sizes=[]
        while left:
            block=piece(min(left))
            left-=block
            sizes.append(len(block))
            assert len(block)>=lower
            assert any(all(len(piece(y,x))<k for y in adj[x]) for x in block)
        assert len(sizes)==k//2
        print('n',n,'k',k,'sizes',sorted(sizes),'cuts',ans)
    else:
        print('n',n,'k',k,'no such partition')
    return ans

if __name__=='__main__':
    if not __debug__:raise RuntimeError('do not use -O')
    assert example(14,6,[[13]*3]*2+[[11,11]]*4+[[11,12]]) is not None
    assert example(14,6,[[15]*13]) is None
    assert example(14,6,[[188]]) is not None
    assert example(14,6,[[189]]) is None
    assert example(14,6,[[195]]) is None
    # joining two groups of six 16-edge arms via one edge
    assert example(14,6,[[16]*6,[16]*6]) is None
