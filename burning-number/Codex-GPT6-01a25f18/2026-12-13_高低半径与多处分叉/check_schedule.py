"""Direct checks for Theorem C. No input files or third-party packages."""


def assigned(k, extras, A):
    b = len(extras)
    H = [min(b-2,t*b//k) for t in range(k-1)] + [b-1,b]
    tickets = []
    for i,(u,v) in enumerate(zip(H,H[1:])):
        assert 0 <= v-u <= 1
        if v == u:
            tickets.append([k-1-A])
        else:
            tickets.append([k-1]*(1+extras[u]))
    needs = sorted((v-i for i,row in enumerate(tickets) for v in row if v>i),reverse=True)
    assert len(needs)<k and all(v<=k-1-i for i,v in enumerate(needs)), (k,extras,A,needs)
    return H,needs


def check():
    checked = 0
    for k in range(2,25):
        for b in range(2,k):
            for s in range(b,k+1):
                # Sorted positive partitions, equivalently b-1 cuts of s.
                minA = (2*k*(s-1)-s + 2*(k-b)-1)//(2*(k-b))
                if minA >= k:continue
                def rows(rest,n,lo,prefix):
                    if n==1:
                        if rest>=lo:yield prefix+(rest,)
                        return
                    for x in range(lo,rest//n+1):
                        yield from rows(rest-x,n-1,x,prefix+(x,))
                for e in rows(s,b,1,()):
                    assigned(k,e,minA)
                    checked += 1
    print('Theorem C, K=2..24, weakest allowed A:',checked,'PASS')
    print('K=12, prefix counts and demands:',assigned(12,(1,1,1,2),6))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('do not use -O')
    check()
