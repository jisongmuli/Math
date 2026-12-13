"""Integer verification of the small base in note 02. Needs networkx."""
from itertools import combinations
import hashlib
import networkx as nx

def covers(tree):
    v=list(tree)
    n=len(v)
    columns=[]
    for r in range(1,4):
        B=[]
        for x in v:
            d=nx.single_source_shortest_path_length(tree,x,cutoff=r)
            B.append(sum(1<<j for j,y in enumerate(v) if y in d))
        columns.append(B)
    universe=(1<<n)-1
    for k,C in enumerate(columns[2]):
        for j,B in enumerate(columns[1]):
            miss=universe & ~(B|C)
            for i,A in enumerate(columns[0]):
                if not(miss & ~A):
                    centers=(v[i],v[j],v[k])
                    assert all(any(nx.shortest_path_length(tree,x,y)<=r for r,x in enumerate(centers,1)) for y in v)
                    return centers
    raise AssertionError(list(tree.edges))

if __name__=='__main__':
    count=0
    for T in nx.nonisomorphic_trees(15):
        covers(T)
        count+=1
    assert count==7741
    print('Every unlabelled tree on 15 vertices passed using radii 1, 2, 3:',count)
