from functools import lru_cache
def game(H):
 @lru_cache(None)
 def V(S):
    if len(S)==1:return 0
    b=[V(S[:j]+S[j+1:]) for j in range(len(S))]
    return max(min(c+max(-z,z-2*((q-i)%H)) for i,c in zip(S,b)) for q in S for z in range(H+1))
 return V
if __name__=='__main__':
 for h in range(2,13):
    V=game(h)
    print(h,[V(tuple(range(i))) for i in range(2,h+1)])
