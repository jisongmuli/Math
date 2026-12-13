"""Integer arithmetic for the conditional leaf count in note 08."""
def threshold(k):
    assert k>=5
    def ok(a):
        j=(3*a-2)//2
        B=k+1-4*j
        return B>0 and B*B>=(a-1)*(a//2)**2
    lo,hi=1,k
    while hi-lo>1:
        a=(lo+hi)//2
        if ok(a): lo=a
        else: hi=a
    assert ok(lo) and not ok(hi)
    d=max(1,lo-3)
    d+=(k-d)%2
    return lo,d,(k-d)//2
if __name__=='__main__':
    print("k A d_lower leaves_upper")
    for k in (50,100,200,1000,10000,1000000,10**9,10**12):
        print(k,*threshold(k))
