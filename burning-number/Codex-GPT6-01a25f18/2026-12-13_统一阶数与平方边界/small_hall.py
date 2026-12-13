"""Small k completion of the short-branch lemma. Each line verifies all admissible integer profiles."""
from itertools import permutations
def profiles(p,maxb,budget):
    if p==0:
        yield ()
    else:
        for x in range(min(maxb,budget),-1,-1):
            for tail in profiles(p-1,x,budget-x):
                yield (x,)+tail
def test(b,L,q):
    for z in permutations(range(len(b)),q):
        w=[x+1 for x in b]
        for a,i in enumerate(z,1):
            w[i]=max((b[i]+2)//2,b[i]+2-2*a)
        if all(x<=L-i for i,x in enumerate(sorted(w,reverse=True))):
            return True
    return False
if __name__=='__main__':
    for L in range(2,13):
        count=bad=0
        for q in range(1,(L-1)//2+1):
            for b in profiles(L-q,L-2,L*(q+1)+q):
                count+=1
                if not test(b,L,q):
                    bad+=1
                    if bad<7:print("uncovered",L+1,b)
        print(L+1,count,bad)
