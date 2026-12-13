"""Independent completeness check of the reduced skeleton list via leaf insertion.
Also check the final Java log and the two sets of multiplicities."""
from pathlib import Path
from math import comb
import re
def canonical(parent):
    adj=[[] for _ in parent]
    for i,p in enumerate(parent[1:],1):
        assert 0<=p<i
        adj[i].append(p)
        adj[p].append(i)
    def f(u,v):
        return '('+''.join(sorted(f(w,u) for w in adj[u] if w!=v))+')'
    return min(f(i,-1) for i in range(len(parent)))
def reduced():
    rows={i:{} for i in range(1,12)}
    rows[1][canonical([-1,0])]=[-1,0]
    for m in range(1,11):
        for p in rows[m].values():
            # Insert a leaf at any existing internal vertex.
            for i in range(m+1):
                if (i!=0)+p.count(i)>=3:
                    q=p+[i]
                    rows[m+1][canonical(q)]=q
            if m>9: continue
            # Or insert at a new trivalent vertex on any edge.
            for i in range(1,m+1):
                q=p[:i]+[p[i],i]+[i]+[j+(2 if j>=i else 0) for j in p[i+1:]]
                rows[m+2][canonical(q)]=q
    return rows
def main():
    rows=reduced()
    given=[list(map(int,line.split())) for line in Path('skeletons.txt').read_text().splitlines()]
    shapes=set().union(*(set(a) for a in rows.values()))
    assert len(given)==len(shapes)==66 and {canonical(p) for p in given}==shapes
    print("Independent skeleton counts", [len(a) for a in rows.values()])
    lines=Path('Long144.log').read_text(encoding='utf-8-sig').splitlines()
    assert len(lines)==67
    total=cases=replays=fallback=0
    for i,(p,s) in enumerate(zip(given,lines),1):
        n=len(p)-1
        assert s.startswith(f"F{i} parent={p} ")
        data={k:int(v) for k,v in re.findall(r"(\w+)=(\d+)",s)}
        assert data['ordered']==comb(143-12*n+n-1,n-1)
        # Ordinary generating functions for groups of equal-parent leaves.
        sizes=[sum(j not in p and p[j]==a for j in range(1,n+1)) for a in range(n+1)]
        weights=[1]*(n-sum(sizes))+[j for b in sizes for j in range(1,b+1)]
        counts=[1]+[0]*(143-12*n)
        for w in weights:
            for j in range(w,len(counts)):
                counts[j]+=counts[j-w]
        assert counts[-1]==data['canonical']
        total+=data['ordered'];cases+=data['canonical']
        fallback+=data['fallback'];replays+=data['replays']
    assert lines[-1]==f'PASS skeletons=66 ordered={total} canonical={cases}'
    print('PASS ordered',total,'canonical',cases,'orders tested',replays,'fallback',fallback)
if __name__=='__main__':main()
