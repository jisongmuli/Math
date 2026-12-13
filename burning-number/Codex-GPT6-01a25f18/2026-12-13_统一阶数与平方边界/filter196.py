"""Supplementary screening only. Depends on prior triple-cut list and on H."""
import sys,json
from pathlib import Path
from itertools import combinations
from collections import Counter
prior=Path('../../codex/proof/cuts.json')
trip={tuple(sorted(t)) for t in json.loads(prior.read_text(encoding='utf-8'))['triples196']}
assert len(trip)==481
first=int(sys.argv[1]) if len(sys.argv)>1 else 97
name=sys.argv[2] if len(sys.argv)>2 else 'pending1.txt'
c=Counter()
with open('left'+str(first)+'.txt','w') as f:
    for s in open(name):
        m,*ds=map(int,s.split())
        num=len(ds)
        assert m+sum(ds)==195
        if ds[-1]>=first:c['new pair cuts']+=1;continue
        if ds[-1]<29:c['theorem 03']+=1;continue
        if any(tuple(sorted((x,y,196-x-y))) in trip for x,y in combinations(ds,2)):
            c['old triple cuts']+=1;continue
        # Every true short branch has height at most 13. Joining a size 14..25
        # with all short ones costs at most 26 root path edges if max short length
        # <=26-d. This also works with any single short branch.
        if any(d<=25 and d+min(13,m)<=26 and d+m+num-1>=27 for d in ds):
            c['first-neighbour']+=1;continue
        f.write(s);c['left']+=1
print(name,first,c)
