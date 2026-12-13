from random import Random
rng=Random(10325)
def graph(m):
    L=2*m
    # compressed star, chain, binary, caterpillar
    c=rng.randint(1,min(m,7))
    g=[[] for _ in range(L+1)]
    for i in range(1,c):
        j=rng.randrange(i);g[i].append(j);g[j].append(i)
    candidates=list(range(c));leaves=[]
    for i in range(c,L+1):
        j=rng.choice(candidates)
        g[i].append(j);g[j].append(i)
        if j>=c:candidates.remove(j)
        if rng.randrange(6)==0 and j<c:candidates.append(i)
        candidates.append(i)
    leaves=[i for i in range(L+1) if len(g[i])<=1]
    if len(leaves)>m:return graph(m)
    labels=leaves+rng.choices(list(range(L+1)),k=m-len(leaves))
    return g,labels
def dist(g):
    def row(a):
        d=[-1]*len(g);d[a]=0
        q=[a]
        for u in q:
            for v in g[u]:
                if d[v]<0:q.append(v);d[v]=d[u]+1
        return d
    return list(map(row,range(len(g))))
def steps(g,A,d):
    D=dist(g)
    orders=[]
    best=0
    for i,a in enumerate(D):
        seq=sorted((0 if a[x]<=d[j]+1 else (a[x]+d[j])//2) for j,x in enumerate(A))
        p=next((z for z,u in enumerate(seq) if u>z),len(seq))
        if p>best:best=p
    return best,max(map(max,D)),sum(len(x)==1 for x in g)
for m in range(5,25):
    stats={};example=None
    for it in range(1500):
        g,A=graph(m)
        d=rng.choices(range(4),k=m) if it%2 else [it%4//2]*m
        p,diam,f=steps(g,A,d)
        if p>4:continue
        if example is None or p<example[0] or (p==example[0] and diam>example[1]):
            example=(p,diam,list((i,j) for i,n in enumerate(g) for j in n if i<j),A,d)
        stats[p]=max(stats.get(p,0),diam)
    print(m,stats,example if m in [6,8,10,15] else '',flush=True)

