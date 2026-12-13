import functools
import itertools
import networkx as nx
import sys
from math import isqrt

def preprocess(tree,k):
    dist = [[1000]*len(tree) for _ in tree]
    balls = [[0]*len(tree) for _ in range(k)]
    touch = [[0]*len(tree) for _ in range(k)]
    for x, row in enumerate(dist):
        for y,d in nx.single_source_shortest_path_length(tree,x).items():
            row[y]=d
        for r in range(k):
            balls[r][x] = sum(1<<y for y,d in enumerate(row) if d<=r)
            touch[r][x] = sum(1<<y for y,d in enumerate(row) if d<=r+1)
    return dist,balls,touch

def cover(n, balls, remaining, uncovered):
    @functools.cache
    def can(radii, todo):
        if not todo: return True
        if not radii: return False
        best = None
        for v in range(n):
            if todo & (1 << v):
                choices = set()
                for r in radii:
                    next_radii = tuple(x for x in radii if x != r)
                    for b in balls[r]:
                        if b & (1 << v):
                            choices.add((next_radii,todo & ~b))
                if best is None or len(choices)<len(best):
                    best=choices
        ordered = sorted(best, key=lambda item: item[1].bit_count())
        return any(can(*item) for item in ordered)
    return can(remaining,uncovered)

def connected_growing(n, k, balls, touch):
    full=(1<<n)-1
    @functools.cache
    def reachable(r, current):
        if current==full: return True
        if r==k: return False
        return any(reachable(r+1, current|b) for b,t in zip(balls[r],touch[r]) if r==0 or (t & current))
    return reachable(0,0)

def item(n,k, tree, balls, center, good):
    edges=sorted(tuple(sorted(edge)) for edge in tree.edges())
    print({'n':n,'k':k,'edges':edges,'center':center,'largest_ok':good},flush=True)

checks=('center','connected_order','all_leaves_zero')
failed=set()
for n in range(2,18):
    k=isqrt(n-1)+1
    full=(1<<n)-1
    for tree in nx.nonisomorphic_trees(n):
        dist, balls, touch=preprocess(tree,k)
        degrees=dict(tree.degree())
        if 'center' not in failed:
            ecc=[max(row) for row in dist]
            centers=[v for v,e in enumerate(ecc) if e==min(ecc)]
            if all(not cover(n,balls,tuple(range(k-1)),full & ~balls[k-1][c]) for c in centers):
                print('First-source at any center fails:')
                item(n,k,tree,balls,centers,[v for v in tree if cover(n, balls,tuple(range(k-1)),full & ~balls[k-1][v])])
                failed.add('center')
        if 'connected_order' not in failed and not connected_growing(n,k,balls,touch):
            print('Increasing-radius connected order fails:')
            item(n,k,tree,balls,None,[v for v in tree if cover(n,balls,tuple(range(k-1)),full & ~balls[k-1][v])])
            failed.add('connected_order')
        if 'all_leaves_zero' not in failed:
            misses=[v for v,d in degrees.items() if d==1 and not cover(n,balls,tuple(range(1,k)),full & ~(1<<v))]
            if misses:
                print('Giving the singleton to an arbitrary leaf fails:')
                item(n,k,tree,balls,misses,None)
                failed.add('all_leaves_zero')
        if len(failed)==len(checks): sys.exit(0)
    print('Checked all trees of order',n,'Unrefuted:',[x for x in checks if x not in failed],flush=True)
