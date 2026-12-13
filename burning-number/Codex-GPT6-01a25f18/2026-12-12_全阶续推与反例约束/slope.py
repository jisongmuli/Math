from itertools import combinations
from functools import lru_cache
def value(H):
 @lru_cache(None)
 def V(S):
    if len(S)<=1:return 0
    b=sorted([(V(S[:j]+S[j+1:]),v) for j,v in enumerate(S)])
    B=b[0][0];l=r=b[0][1];u=B
    for w,j in b[1:]:
        B=max(B,(w+u)//2-(r-l))
        if j<l:l=j;u=w
        r=max(r,j)
    return max(B,u+H-2*(r-l))
 return V
if __name__=='__main__':
 for H in range(2,17):
    V=value(H);x=tuple(range(H)); vals=[V(x[:i]+x[i+1:]) for i in x]
    print(H,V(x),vals)
