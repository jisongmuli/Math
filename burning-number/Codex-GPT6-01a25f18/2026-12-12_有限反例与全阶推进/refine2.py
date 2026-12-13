from plans2 import *
def refined(q,ds,ns):
    n=ds.count(0)
    other=[coarse(q,d) for d in ds if d!=0]+[list(radii(q,v)) for v in ns]
    for j in range(n+1):
        opts=[[(q-2,),(6,3),(6,1,2)]]*j+[[(q-1,),(6,2),(6,1,0)]]*(n-j)
        if not assign(q,opts+other):return False
    return True
def scan(q):
    fail=[]
    for x,ds,ns in states(q):
        if not assign(q,[coarse(q,d) for d in ds]+[list(radii(q,n)) for n in ns]) and not refined(q,ds,ns):
            fail.append((x,ds,ns))
    print(q,len(fail))
    for v in fail:print(v)
if __name__=='__main__':
    for q in range(11,15):scan(q)
