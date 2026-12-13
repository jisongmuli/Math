"""Alternative to the critical jump classification for exactly four parameter pairs."""
from itertools import combinations_with_replacement
from pathlib import Path
import gzip,json,sys

def jump(k,p):
    # Increasing attachment positions, equal positions allowed.
    N=k*(k-p)
    radii=list(range(k//2-p,k//2))
    left=[2*r+1 for r in range(k) if r not in radii]
    count=0
    for X in combinations_with_replacement(range(N),p):
        forbidden=set(); inserted=0
        for x,r in zip(X,radii):
            e=k-1-2*r
            forbidden.update(range(x+inserted+1,x+inserted+1+e))
            inserted+=e
        assert sum(left)==N+inserted
        def visit(sofar,remaining):
            if not remaining:return True
            for i,w in enumerate(remaining):
                if sofar+w not in forbidden and visit(sofar+w,remaining[:i]+remaining[i+1:]):return True
            return False
        assert visit(0,left)
        count+=1
    print('unsplit blocks',k,p,count)

def produce(path):
    from boxes import solve
    from generate_proofs import phase_ids
    out={}
    for k,p,pool in [(28,6,None),(36,7,(2,4))]:
        tree={}
        assert solve(k,p,only=pool,trace=tree)[1] is None
        actions=phase_ids(k,p,pool)
        out[str(k)]=[[X,actions[v]] for X,v in tree.items()]
    path.write_bytes(gzip.compress(json.dumps(out).encode(),mtime=0))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    path=Path(__file__).with_name('boundary.json.gz')
    if '--generate' in sys.argv: produce(path)
    from verify_proofs import check_phase
    pairs={(k,p) for p in range(1,8) for k in range(p+1,38)
           if k%2==0 and p<=(k+1)//2 and p*(p+1)==2*(k-p-1)}
    assert pairs=={(6,2),(10,3),(28,6),(36,7)}
    data=json.loads(gzip.decompress(path.read_bytes()))
    for k,p in sorted(pairs):
        if p<=3:jump(k,p)
        else:print('extra phase boxes',k,p,check_phase(k,p,data.pop(str(k))))
    assert not data
