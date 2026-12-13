import itertools, functools, random
import numpy as np
import networkx as nx
from scipy.optimize import linprog
def analyze(tree, budgets):
    n=len(tree)
    m=max(max(R) for R in budgets)
    balls=[]
    for u in range(n):
        row=nx.single_source_shortest_path_length(tree,u)
        balls.append([sum(1<<v for v,d in row.items() if d<=r) for r in range(m+1)])
    @functools.lru_cache(None)
    def covers(todo,R):
        if not todo: return True
        if not R: return False
        return any(covers(todo&~u[R[-1]],R[:-1]) for u in balls)
    full=(1<<n)-1
    for R in budgets:
        if covers(full,R): continue
        options=[(r,b[r]) for r in sorted(set(R)) for b in balls]
        rows=[[-(bool(b&(1<<v))) for r,b in options] for v in range(n)]
        rows.extend([[int(r==s) for r,b in options] for s in sorted(set(R))])
        bounds=[-1]*n+[R.count(r) for r in sorted(set(R))]
        sol=linprog(np.ones(len(options)),A_ub=rows,b_ub=bounds,method='highs')
        if sol.success:
            print('Witness',n,sorted(tree.edges()),R,[(i%n,options[i][0],round(x,6)) for i,x in enumerate(sol.x) if x>1e-6],flush=True)
            return True
    return False
all_budgets=[R for k in range(2,5) for R in itertools.combinations_with_replacement(range(1,6),k) if len(set(R))>=2]
for n in range(5,22):
    eligible=[R for R in all_budgets if sum(2*r+1 for r in R)>=n]
    rng=random.Random(n+108)
    candidates=nx.nonisomorphic_trees(n) if n<13 else (nx.from_prufer_sequence([rng.randrange(n) for _ in range(n-2)]) for _ in range(1800))
    for t in candidates:
        if analyze(t,eligible): quit()
    print('Complete',n,flush=True)
