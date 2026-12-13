"""Exact count of failed tests on a path rooted at its middle."""
from prefix import tree_code,score,nx
from fractions import Fraction
from math import factorial
def expected(k):
    T=tree_code(nx.path_graph(2*k+1),k)
    total=factorial(k)  # q=0 always fails
    for mask in range((1<<k)-1):
        copies=factorial(mask.bit_count())*factorial(k-1-mask.bit_count())
        for r in range(k):
            if mask>>r&1:continue
            for x in range(1,2*r+2):
                S,t=(mask,-x) if x<=r else (mask|1<<r,2*r+1-x)
                total+=copies*(score(T,S)<t)
    return Fraction(total,factorial(k))
for k in range(3,10):
    n=2*k+1
    E=expected(k)
    print(k,n,E,E-n)
