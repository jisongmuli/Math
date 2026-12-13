import numpy as np,networkx as nx,itertools as it
def fail(k,dist,vi,di,t):
    D=dist[:,vi];C=np.sort(np.where(D<=di,0,(D+di+1)//2),axis=1)
    return np.all(np.any(C[:,:t]>np.arange(t),axis=1))
rng=np.random.default_rng(174523)
for k in range(3,22):
    seen=0;best=-1
    for l in range(180):
      if l==0:H=nx.path_graph(k)
      elif l<20:
        H=nx.Graph(); arms=rng.integers(2,min(6,k));z=1
        for arm in [1+a for a in rng.multinomial(k-1-arms,[1/arms]*arms)]:
            nx.add_path(H,[0]+list(range(z,z+arm)));z+=arm
      else:H=nx.from_prufer_sequence(rng.integers(0,k,size=k-2).tolist())
      dist=nx.floyd_warshall_numpy(H,nodelist=range(k)).astype(int)
      t=k//2
      for j in range(15):
        leaves=[v for v in H if H.degree(v)==1] if j<=8 else list(H)
        q=100
        vi=rng.choice(leaves,size=(q,k-1),replace=True)
        di=rng.integers(0,max(k//3,2),size=(q,k-1)) if j%2 else rng.integers(0,max(k//3,2),size=(q,1))
        if j%2==0:di=np.repeat(di,k-1,axis=1)
        D=dist[:,vi];C=np.sort(np.where(D<=di,0,(D+di+1)//2),axis=2)
        f=np.where(np.all(np.any(C[:,:,:t]>np.arange(t),axis=2),axis=0))[0]
        if len(f):
            idx=f[0]
            print('FAIL',k,list(H.edges),vi[idx].tolist(),di[idx].tolist(),C[:,idx,:t].tolist(),flush=True);raise SystemExit()
        seen+=q
    print('pass',k,seen,flush=True)
