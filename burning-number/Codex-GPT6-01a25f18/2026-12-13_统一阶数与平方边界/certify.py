"""Make and verify an exact, symmetric integer table for all rooted orders."""
import numpy as np
import struct,json,sys
from pathlib import Path
from cuts import cuts

def database(k):
    N=k*k
    L=1<<k
    with open(f'k{k}.rows','rb') as fp:
        get=lambda: struct.unpack('>i', fp.read(4))[0]
        assert get()==k
        p={}
        for n in range(1,N):
            cnt=get()
            assert cnt>0
            x=np.frombuffer(fp.read(L*cnt),np.int8).reshape((cnt,L))
            p[n]=x
        assert not fp.read()
    return p
def compare(k):
    ff=database(k)
    z=np.load(f'profiles{k}_{k*k-1}.npz')
    # Reapply the edge-only cutoff when comparing a stronger shared-root database.
    small=np.array([min(-1,-((1<<k)-1-s).bit_length()) for s in range(1<<k)])
    for n,row in ff.items():
        py=z[f'n{n}']
        java=np.maximum(row,small)
        J=set(map(tuple,java));P=set(map(tuple,py))
        assert P<=J,(k,n,'extra python')
        for x in J-P:assert np.any((py<=x).all(axis=1)),(k,n,'extra java')
    print('independent DP check',k,'all',len(ff),'orders',flush=True)
def solve(k):
    from scipy.optimize import linprog
    from fractions import Fraction
    from math import lcm
    F=(1<<k)-1;N=k*k; C=list(cuts(k))
    w=len(C)//2
    sv,tv,cv=np.array(C[:w]).T
    ff=database(k)
    eq=np.array([(cv==n).astype(float)+(cv==N-n).astype(float) for n in range(N//2+1)])
    # Delayed constraint generation, add current worst row of each order.
    ids=set()
    for step in range(500):
        points=sorted(ids)
        A=np.array([(ff[n][j,sv]<tv).astype(float)+(ff[n][j,F^sv]<-tv) for n,j in points])
        b=np.array([n for n,j in points])
        res=linprog(np.r_[np.zeros(w),1],A_ub=np.c_[A,-np.ones(len(A))] if points else None,b_ub=b if points else None,
           A_eq=np.c_[eq,np.zeros(len(eq))],b_eq=np.ones(len(eq)))
        assert res.success
        x=res.x[:w]
        if res.fun>1e-6:print('gap',res.fun);return
        sub=x>1e-8
        q=sv[sub];t=tv[sub];v=x[sub]
        changed=False
        for n,a in ff.items():
            loss=(((a[:,q]<t).astype(float)+(a[:,F^q]<-t))*v).sum(axis=1)-n
            if loss.max()>1e-7:
                ids.add((n,int(np.argmax(loss))))
                changed=True
        if not changed:break
    print('LP',k,'steps',step,'active rows',len(ids),'support pairs',sum(sub),flush=True)
    # A feasible distribution with small integer multiplicities.
    from scipy.optimize import milp,LinearConstraint,Bounds
    for scale in range(1+(k%2==0),9,1+(k%2==0)):
        for it in range(100):
            points=sorted(ids)
            A=np.array([(ff[n][j,sv]<tv).astype(float)+(ff[n][j,F^sv]<-tv) for n,j in points])
            b=np.array([n for n,j in points])
            b0=np.ones(len(eq))*scale
            res=milp(np.zeros(w),integrality=np.ones(w),constraints=[LinearConstraint(A,ub=b*scale),LinearConstraint(eq,b0,b0)],options=dict(time_limit=5))
            if res.x is None:break
            y=np.rint(res.x).astype(int)
            ids0=len(ids)
            sub=y>0
            q=sv[sub];t=tv[sub];v=y[sub]
            for n,a in ff.items():
                loss=((a[:,q]<t).astype(int)+(a[:,F^q]<-t).astype(int))@v-n*scale
                if loss.max()>0:ids.add((n,int(np.argmax(loss))))
            if len(ids)==ids0:
                cert=dict(k=k,scale=scale,pairs=[[int(a),int(b),int(c)] for a,b,c in zip(q,t,v)])
                Path(f'plan{k}.json').write_text(json.dumps(cert,indent=1))
                return
    print('no small integral certificate yet')
def verify(k):
    ff=database(k)
    data=json.loads(Path(f'plan{k}.json').read_text())
    scale=data['scale'];F=(1<<k)-1;N=k*k
    assert data['k']==k and type(scale)==int and scale>0
    grid=[0]*(N+1)
    tests=[]
    for s,t,v in data['pairs']:
        assert all(type(u)==int for u in [s,t,v]) and 0<=s<=F and v>0
        assert -max(0,(F^s).bit_length()-1)<=t<=max(0,s.bit_length()-1)
        cost=sum(2*j+1 for j in range(k) if (s>>j)&1)-t
        assert 0<=cost<=N
        grid[cost]+=v;grid[N-cost]+=v
        tests.extend([(s,t,v),(s^F,-t,v)])
    assert grid==[scale]*(N+1)
    for n,a in ff.items():
        cnt=sum(v*(a[:,s]<t).astype(np.int64) for s,t,v in tests)
        assert cnt.max()<=scale*n,(n,cnt.max())
    print('PASS',k,'orders',len(ff),'rows',sum(map(len,ff.values())),'scale',scale,'tests',len(tests), flush=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        k=int(arg)
        if k<=6:compare(k)
        if '--new' in sys.argv[0] or not Path(f'plan{k}.json').is_file():solve(k)
        verify(k)
