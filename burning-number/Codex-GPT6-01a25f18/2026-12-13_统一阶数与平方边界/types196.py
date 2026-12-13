"""Centroid candidates. No input from 195-specific certificates."""
import json,sys
from pathlib import Path
from collections import Counter
def gen(n=196,k=14,bans=(),triples=()):
    forbidden={tuple(sorted(t)) for t in triples}
    extra=set(bans)
    allowed=[a for a in range(k,n//2+1) if a not in extra and a not in (2*k-2,2*k-1)]
    ok={a:{b for b in allowed if tuple(sorted((a,b,n-a-b))) not in forbidden} for a in allowed}
    def visit(seq,rem,opt):
        l=len(seq)
        if l>=2 and rem+l<=2*k-2:
            if not any(d+rem<=2*k-2 and d+rem+l-1>=2*k-1 for d in seq):
                yield (rem,)+seq
        for i,d in enumerate(opt):
            if d>rem:break
            if d<=2*k-2 and d+l>2*k-2:continue
            yield from visit(seq+(d,),rem-d,[x for x in opt[i:] if x in ok[d]])
    yield from visit((),n-1,allowed)
def save(rows,name):
    with open(name,'w') as f:
        for r in rows:f.write(' '.join(map(str,r))+'\n')
if __name__=='__main__':
    tri=json.load(open('../../codex/proof/cuts.json'))['triples196']
    for t in ([],tri):
        rows=list(gen(triples=t))
        print(len(rows),Counter(map(len,rows)))
        save(rows,'tri.txt' if t else 'all.txt')
