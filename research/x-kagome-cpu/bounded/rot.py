import numpy as np, pair

def coords(L):
    A=np.array([[1.0,0.0],[0.5,np.sqrt(3)/2]])
    off=np.array([[0.5,0.0],[0.25,np.sqrt(3)/4],[0.75,np.sqrt(3)/4]])
    pos=[]
    for x in range(L):
        for y in range(L):
            for s in range(3):
                pos.append(x*A[0]+y*A[1]+off[s])
    return np.array(pos)

def c3_perm(L):
    pos=coords(L)
    N=len(pos)
    # rotation by 120 deg about origin
    th=2*np.pi/3
    R=np.array([[np.cos(th),-np.sin(th)],[np.sin(th),np.cos(th)]])
    rp=pos@R.T
    # torus vectors
    T1=L*np.array([1.0,0.0]); T2=L*np.array([0.5,np.sqrt(3)/2])
    perm=np.full(N,-1)
    for i in range(N):
        d=pos-rp[i]
        # reduce
        best=1e9; bj=-1
        for j in range(N):
            dd=pos[j]-rp[i]
            # min image
            # solve dd = m T1 + n T2
            M=np.stack([T1,T2],1)
            mn=np.linalg.solve(M, dd)
            mn=mn-np.round(mn)
            v=M@mn
            dist=np.linalg.norm(v)
            if dist<best:
                best=dist; bj=j
        if best>1e-6:
            raise RuntimeError((i,best))
        perm[i]=bj
    if len(set(perm))!=N: raise RuntimeError('not perm')
    return perm

for L in (2,8):
    p=c3_perm(L)
    p3=p[p[p]]
    print(L,'perm ok', np.array_equal(p3, np.arange(3*L*L)), 'fixed', np.sum(p==np.arange(len(p))))
    # bonds preserved?
    b=pair.kagome(L,L)
    bonds=set(tuple(sorted(q[:2])) for q in b)
    rb=set(tuple(sorted((int(p[i]),int(p[j])))) for i,j,_,_ in [(q[0],q[1],0,0) for q in b])
    print(' bonds preserved', bonds==rb)
