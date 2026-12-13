from itertools import *
def parts(n,lo=3):
 if n==0:yield []
 for x in range(lo,n+1):
    for a in parts(n-x,x):yield a+[x-1]
def test(M):
 k=sum(M)+len(M)
 rs=sorted(min(k//2, max(2*t,t+(j*(k-1)+m-1)//m)) for t,m in enumerate(M) for j in range(m))
 return rs,max(x-i for i,x in enumerate(rs))
for k in range(6,43):
 a=[(test(M)[1],M,test(M)[0]) for M in parts(k)]
 print(k,max(a),sum(i>0 for i,m,r in a),len(a))
