"""Integer checks for Sections 1, 2 and 4 of the all-k supplement.
Run python -B check_radius.py in this directory. Python standard library only.
"""
from itertools import combinations_with_replacement as cwr
from plans2 import radii, assign
from signatures import states
from refine4 import cases
def costly():
    results=[]
    for q in range(11,21):
        for x in range(-1,3):
            m=3*q-5
            forced=int(x==-1)
            for v in range(1,(q*q-x-q*forced)//m+1):
                M=2*q+2*v-1-x-forced
                if M<m:continue
                low=q*q-x-v*M
                high=q*q-x-v*m
                if 0<low and high<q:continue
                results.append((q,x,v,m,M,low,high))
    if results!=[(12,-1,4,31,31,21,21),(12,0,4,31,31,20,20)]:
        raise ValueError(results)
    print("expensive, handled at center:",results)
def ordinary():
    total=0
    for q in range(11,42):
        for s in (2,3,4):
            g=q-s
            for x in range(-1,3):
                h=s+2-x
                if g*h<q*s-x:continue
                if (q,s,x)==(11,4,-1):continue # explicit assignment in text
                for small in cwr(range(h+1),5):
                    if not sum(small)+(g-5)*small[-1]<=q*s-x<=sum(small)+(g-5)*h:continue
                    if not assign(s+5,[list(radii(q,q+e)) for e in small]):
                        raise ValueError((q,x,s,small))
                    total+=1
    print('ordinary, PASS five smallest:',total)
def expected(q):
    if q%2:
        t=(q-1)//2
        return {(-1,(2,)*t,(q,q),(0,0,0)),
                (0,(1,)+(2,)*t,(),(0,0,0)),
                (1,(2,)*(t+1),(),(0,0,0))}
    t=q//2
    out={(-1,(1,)+(2,)*(t-1),(q,),(0,0,0)),
         (-1,(2,)*t,(q+1,),(0,0,0)),
         (0,(2,)*t,(q,),(0,0,0))}
    if q==12:out.add((-1,(-1,)*5,(20,),(0,0,0)))
    return out
def mixed():
    total=0
    for q in range(11,27):
        count=0
        extra=set()
        for x,ds,ns in states(q):
            count+=1
            extra.update(cases(q,x,ds,ns))
        if extra!=expected(q):raise ValueError((q,extra^expected(q)))
        total+=count
        print("q=%d initial size lists=%d geometric cases=%d PASS"%(q,count,len(extra)),flush=True)
    print('mixed, PASS initial size lists:',total)
if __name__=='__main__':
    costly()
    ordinary()
    mixed()
