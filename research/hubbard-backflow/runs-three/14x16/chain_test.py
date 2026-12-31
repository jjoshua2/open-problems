import sys,numpy as np,time; sys.path[:0]=["/home/claude/u12r/research/hubbard-backflow/entry/wide"]; import rbf_three_positions as T
D="/home/claude/w14/P3/"; f=T.build(D+"state.npz"); g=T.build(D+"state.npz"); z=np.load(D+"configs.npz"); x=z["x"][:16].copy(); L=224; rng=np.random.default_rng(5); l=f(x); t=time.time(); worst=0; acc=0; mn=0; low=0
nb=lambda s: rng.choice([(s//16)*16+(s+1)%16,(s//16)*16+(s-1)%16,(s+16)%L,(s-16)%L])
for step in range(int(sys.argv[1])):
    y=x.copy()
    for r in range(16):
        sp=rng.integers(2)*L; i=rng.choice(np.flatnonzero(x[r,sp:sp+L])); j=nb(i)
        if not x[r,sp+j]: y[r,sp+i]=0; y[r,sp+j]=1
    m=f(y); a=rng.random(16)<np.exp(2*(m-l).real); ok=a&(y!=x).any(1); acc+=ok.sum(); x[ok]=y[ok]; l[ok]=m[ok]
    if step%50==49:
        F=g(np.concatenate([x[:8][k:k+1] for k in range(8)]+[x[8:]])[rng.permutation(16)][:0].reshape(0,2*L)) if 0 else None
        h=T.build(D+"state.npz"); e=np.array([h(x[k:k+1])[0] for k in range(16)]); worst=max(worst,abs(np.exp(l-e)-1).max()); pl,ps=h.parts(x); mn=min(mn,(pl.min(0)-pl.max(0)).min())
print("steps",step+1,"accepted",acc,"largest relative error along chains",worst,"smallest copy log ratio",mn,"time",time.time()-t)
