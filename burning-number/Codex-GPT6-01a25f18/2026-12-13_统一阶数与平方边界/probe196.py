import numpy as np,sys,struct
def readrows(path):
    with open(path,'rb') as f:
        get=lambda:struct.unpack('>i',f.read(4))[0]
        k=get()
        def tab():
            n=get()
            return np.frombuffer(f.read(n<<k),np.int8).reshape(n,1<<k)
        rows=[(tab(),tab()) for _ in range(1+get())]
    return list(zip(*rows))
if __name__=='__main__':
    ff,gg=readrows(sys.argv[1])
    masks=np.arange(1<<14)
    C=sum((masks>>j&1)*(2*j+1) for j in range(14))
    for i,a in enumerate(ff):
        if not len(a):continue
        u=a.max(axis=0)
        pure=C[u<0].min(initial=999)
        core=C[(u<=12)&(masks<8192)].min(initial=999)
        print(i+1,len(a),pure-i-1,core-max(i+1-13,0),sum((C==i+1)&(u<0)),u[C==i+1].min(initial=99))
