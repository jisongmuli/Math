"""List every unlabelled reduced skeleton allowed by the length bound."""
import networkx as nx
from itertools import count
from pathlib import Path
def skeletons():
    for m in range(1,12):
        for g in nx.nonisomorphic_trees(m+1):
            if any(g.degree(v)==2 for v in g): continue
            root=max(g,key=g.degree)
            pos={root:0}
            parent=[-1]
            for a,b in nx.bfs_edges(g,root):
                pos[b]=len(pos)
                parent.append(pos[a])
            yield parent
if __name__=='__main__':
    rows=list(skeletons())
    assert len(rows)==66
    Path('skeletons.txt').write_text(''.join(' '.join(map(str,p))+'\n' for p in rows),encoding='ascii')
    print(len(rows),"skeletons")
