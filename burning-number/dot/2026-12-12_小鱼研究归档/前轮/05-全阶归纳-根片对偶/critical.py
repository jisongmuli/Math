from beat import *
import networkx as nx
def gt(s):
 g=nx.Graph(); stack=[]; t=0
 for c in s:
    if c=="(": 
        g.add_node(t)
        if stack:g.add_edge(stack[-1],t)
        stack.append(t);t+=1
    else:stack.pop()
 return g
def shape(s):
 g=gt(s); D=nx.diameter(g)
 return (D,tuple(sorted(i for _,i in g.degree() if i>=3)))
for k,d in [(3,6),(4,12),(5,20),(6,30),(7,42)]:
 a=make(k,d)
 for j in range(k//2,k):
    e=k*k-2*j-1
    X=a.F[e][:,a.size-1-(1<<j)]
    if j>=1:Y=a.F[e][:,a.size-1-(1<<(j-1))]
    bad=np.where(X>=0)[0]
    print(k,j,e+1,len(bad),sorted({shape(a.T[e][z]) for z in bad})[:9],sorted(set(zip(X[bad].tolist(),Y[bad].tolist()))))

