"""Construct burning covers from Note 07. A graph is a list of neighbor lists, indexed 0..n-1.
Use cover(tree) on a connected simple tree. Return (radius_to_vertex, statistics).
Failure of the sufficient test raises ValueError, and says nothing about burnability.
"""
from math import isqrt
from shallow_subset import solve as shallow

def diameter(g,U=None):
    def sweep(x,trace):
        todo=[(x,-1)]
        if trace:par={}
        for v,f in todo:
            if trace:par[v]=f
            for w in g[v]:
                if w!=f and (U is None or w in U):
                    todo.append((w,v))
        if not trace:
            if len(todo)!=(len(g) if U is None else len(U)):raise ValueError("disconnected")
            return todo[-1][0]
        x=todo[-1][0]
        out=[]
        while x!=-1:
            out.append(x)
            x=par[x]
        return out
    z=0 if U is None else min(U)
    return sweep(sweep(z,False),True)

def spine_branches(g,P,U=None):
    # Direct all off-spine edges away from the spine, returning the components.
    mask=set(P)
    for i,x in enumerate(P):
        for y in g[x]:
            if y in mask or (U is not None and y not in U):continue
            component=[(y,x,1)]
            for v,f,h in component:
                for w in g[v]:
                    if w!=f and (U is None or w in U):
                        component.append((w,v,h+1))
            yield i,component

def make_packets(g,P,a):
    height=[0]*len(P); packets=[]
    for i,comp in spine_branches(g,P):
        if comp[-1][2]<=a:
            height[i]=max(height[i],comp[-1][2])
            continue
        left={}
        for v,f,h in reversed(comp):
            held=[]
            for w in g[v]:
                if w==f:continue
                held.extend(left.pop(w))
                if len(held)>=3*a:
                    packets.append((v,held))
                    held=[]
            held.append(v)
            if len(held)>=a:
                packets.append((None,held))
                held=[]
            left[v]=held
        rem=left[comp[0][0]]
        height[i]=max(height[i],len(rem)) # upper bound, clipped using diameter below
    h=[min(x,i,len(P)-1-i) for i,x in enumerate(height)]
    return h,packets

def assignment(packets):
    sizes=[len(U) for _,U in packets]
    e=sum(n%2==0 for n in sizes);p=len(sizes)
    ans={};skip=0;big=set()
    for odd in [0,1]:
        idx=sorted((i for i,n in enumerate(sizes) if n%2==odd),key=lambda i:-sizes[i])
        for j,i in enumerate(idx):
            while True:
                small=[j] if odd==0 else ([e+j,p+j+skip] if p>1 else [])
                R=(sizes[i]-sum(2*r+1 for r in small)-1)//2
                if R not in big:break
                skip+=1
                assert odd==1 and skip<=e
            big.add(R)
            ans[i]=(R,small)
    return ans,skip

def cover_one(g,U,R,small):
    # Note 06: use the cheaper side, then an open tree tour.
    P=diameter(g,U)
    if len(P)<=2*R+1:return {R:P[len(P)//2]},False
    p=len(P)-2*R-1
    def side(P):
        stop=p-1;extra=[];y=P[stop]
        for i,comp in spine_branches(g,P,U):
            if i-comp[-1][2]<p:
                extra.extend(v for v,f,h in comp)
                if i>=stop:
                    stop=i;y=comp[-1][0]
        return len(extra),P,set(P[:stop+1]+extra),y
    _,P,V,y=min([side(P),side(P[::-1])],key=lambda t:t[0])
    head=P[0]
    parent={head:None};seq=[head]
    for v in seq:
        for w in g[v]:
            if w in V and w not in parent:
                parent[w]=v;seq.append(w)
    special={}
    while y!=head:
        special[parent[y]]=y
        y=parent[y]
    # At each vertex take all returning tours before the single non-returning edge.
    walk=[];stack=[(head,False)]
    while stack:
        v,back=stack.pop()
        walk.append(v)
        if back:continue
        if v in special:stack.append((special[v],False))
        for w in g[v]:
            if w in V and parent.get(w)==v and special.get(v)!=w:
                stack.extend([(v,True),(w,False)])
    assert len(walk)<=sum(2*r+1 for r in small)
    out={R:P[-1-R]};pos=0
    for r in small:
        piece=walk[pos:pos+2*r+1]
        if piece:out[r]=piece[len(piece)//2]
        pos+=2*r+1
    return out,True

def verify(g,centers,k):
    # Multi-source propagation with integer arrival times. No reliance on the spine or groups.
    buckets=[[] for _ in range(k)]
    for r,v in centers.items():
        assert 0<=r<k and 0<=v<len(g)
        buckets[k-1-r].append(v)
    burnt=bytearray(len(g))
    for t,b in enumerate(buckets):
        for v in b:
            if burnt[v]:continue
            burnt[v]=1
            if t+1<k:
                buckets[t+1].extend(w for w in g[v] if not burnt[w])
    assert all(burnt),('uncovered',burnt.count(0))

def cover(g,k=None,a=None):
    if k is None:k=isqrt(len(g)-1)+1
    if a is None:a=k//25
    if not (k>=25 and 1<=a<=k//25 and len(g)<=k*k):
        raise ValueError("need n<=k^2, 1<=a<=k//25")
    if sum(map(len,g))!=2*(len(g)-1):raise ValueError("expected tree")
    P=diameter(g)
    h,packets=make_packets(g,P,a)
    if len(packets)>max(int(a>=3),(a+7)//18):
        raise ValueError("too many packets for the sufficient condition")
    alloc,skip=assignment(packets)
    used=set();centers={};tours=0;shared=0
    for i,(root,U) in enumerate(packets):
        R,small=alloc[i]
        for r in [R]+small:
            assert r not in used and 0<=r<2*a
            used.add(r)
        assert len(U)==sum(2*r+1 for r in [R]+small)
        if root is not None:
            shared+=1
            centers[R]=root
        else:
            C,walked=cover_one(g,set(U),R,small)
            tours+=int(walked)
            centers.update(C)
    plan,loss=shallow(h,k,a,used)
    for r,x in plan:
        assert r not in centers
        centers[r]=P[x]
    verify(g,centers,k)
    return centers,dict(n=len(g),k=k,a=a,packets=[len(U) for _,U in packets],
                        shared_roots=shared,tours=tours,number_skips=skip,rollback=loss)

def example(k,shapes,dense=0):
    # Attach an edge to a fork, then paths of the lengths specified.
    n=k*k;N=n-sum(2+sum(lens) for lens in shapes)-dense
    g=[[] for _ in range(n)]
    def add(x,y):
        g[x].append(y);g[y].append(x)
    for i in range(1,N):add(i-1,i)
    v=N
    for i,lens in enumerate(shapes):
        add((i+1)*N//(len(shapes)+1),v);add(v,v+1);root=v+1;v+=2
        for length in lens:
            u=root
            for _ in range(length):
                add(u,v);u=v;v+=1
    for i in range(dense):
        add(1+i*(N-2)//dense,v);v+=1
    assert v==n
    return g

if __name__=='__main__':
    for k,shape,dense in [(75,[[2,1]],1000),(75,[[2]*5],500),
                           (725,[[28,1],[28,8]],50000)]:
        g=example(k,shape,dense)
        result,stats=cover(g)
        print(stats,'direct propagation passed')
        if k==725:assert stats['number_skips']==1 and stats['tours']==2
        del g
