"""Finite part of the four-layer lemma. Execute python -B audit.py.
No tree is sampled. The possible subtrees are bounded by integer parameters.
"""
from itertools import combinations_with_replacement, product
def ordinary(q,n):
    return min(q-1,n//2,2+n-q)
def types(q,l):
    for d in range(l,5):
        for a in range(d-1,4):
            for e in range(a+2-d):
                f=a+1-d-e
                # A has q-1+e vertices. Join the other children through the root.
                R=min(ordinary(q,2*q-d),q-1-a//2)
                A=min(q-2,(q-1+e)//2,2+e)
                B=min(q-1-a,(q-a+f)//2,(4-a)//2+f)
                yield d,R,A,B
def enough(q,req):
    return len(req)<=q and all(r<=q-1-i for i,r in enumerate(sorted(req,reverse=True)))
def ok(q,regular,special):
    base=[ordinary(q,n) for n in regular]
    groups=[]
    for d,R,A,B in special:
        ways=[[R],[A,B]]
        if B==2: ways.append([A,1,0])
        groups.append(ways)
    return any(enough(q,base+sum(option,[])) for option in product(*groups))
def test(q):
    total=0
    for x in range(3,6):
        for g in range(6-x):
            l=x+g-1
            specs=sorted(set(types(q,l)))
            for u in range(1,(q*q-x-g*q)//(2*q-4)+1):
                for s in combinations_with_replacement(specs,u):
                    required=q*q-x-sum(2*q-d for d,_,_,_ in s)
                    for sizes in combinations_with_replacement(range(q,2*q+2-l),g):
                        if sum(sizes)!=required:continue
                        if not ok(q,sizes,s): raise ValueError((q,x,g,sizes,s))
                        total+=1
    print('PASS q=%d   signatures=%d'%(q,total))
if __name__=='__main__':
    for q in range(6,11):
        test(q)
