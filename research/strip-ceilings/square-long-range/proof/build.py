"""build.py state.pkl UPPER out.py [bits=20]: writes the proof program for a state of the search. The strip tensors are stored as whole numbers with a step for every column
(2^-step), about 2^-bits over the square root of the weight of its bond state: 136 kB instead of 205 kB with 16 bits for every number, and closer to the state found (Left to Solve
holds programs above 200 kB)."""
import sys,pickle,json,zlib,base64,numpy as np
sys.path.insert(0,'/home/user/lr'); sys.path.insert(0,'/home/user/sq')
def load(p):
    S,cps,gs,lay=pickle.load(open(p,'rb')); H=S.W; assert lay==2
    dims=[{int(q):int(k) for q,k in sorted(S.dims(y).items())} for y in range(H)]; A=[]
    for y in range(H):
        a={(s,int(l),int(r)):np.asarray(m,np.float64) for s in (0,1) for r,(l,m) in S.AL[y][s].items()}
        for r in {k[2] for k in a}:
            kk=[k for k in sorted(a) if k[2]==r]; M=np.concatenate([a[k] for k in kk]); u,_,v=np.linalg.svd(M,full_matrices=False); M=u@v; i=0
            for k in kk: n=len(a[k]); a[k]=M[i:i+n]; i+=n
        A.append(a)
    return S,cps,gs,dims,A
def weights(dims,A,it=4000):
    """densities on the bonds (to the right of the tensors), {charge: matrix}, trace 1"""
    H=len(A); d=dims[-1]; n=sum(d.values()); rho={q:np.eye(k)/n for q,k in d.items()}; out=[None]*H
    for i in range(it):
        q0=rho; r=rho
        for y in reversed(range(H)):
            out[y]=r; m={q:np.zeros((k,k)) for q,k in dims[y-1].items()}
            for (s,l,rr),a in A[y].items(): m[l]+=a@r[rr]@a.T
            r=m
        t=sum(np.trace(m) for m in r.values()); rho={q:(m+m.T)/2/t for q,m in r.items()}
        if max(abs(rho[q]-q0[q]).max() for q in rho)<1e-14: break
    print('fixed point after',i,'rounds'); return out
def diagonal(dims,A):
    rho=weights(dims,A); H=len(A); U=[]; w=[]
    for y in range(H):
        u={}; e={}
        for q,m in rho[y].items(): v,x=np.linalg.eigh((m+m.T)/2); o=np.argsort(-v); u[q]=x[:,o]; e[q]=np.clip(v[o],1e-16,None)
        U.append(u); w.append(e)
    return [{(s,l,r):U[y-1][l].T@a@U[y][r] for (s,l,r),a in A[y].items()} for y in range(H)],w
def orth(dims,A):
    """what the program does with the stored numbers: orthonormal columns, one after the other"""
    out=[]
    for y,a in enumerate(A):
        b={}
        for r in dims[y]:
            kk=[k for k in sorted(a) if k[2]==r]; M=np.concatenate([a[k] for k in kk]); Q,R=np.linalg.qr(M); Q=Q*np.where(np.diag(R)<0,-1.,1.); i=0
            for k in kk: n=len(a[k]); b[k]=Q[i:i+n]; i+=n
        out.append(b)
    return out
def loss(dims,A,B,w): return sum(float((w[y][k[2]]*((A[y][k]-B[y][k])**2)).sum()) for y in range(len(A)) for k in A[y])
def pack(dims,A,w,s0,top=18):
    ints=[]; steps=[]; back=[]
    for y,a in enumerate(A):
        e={r:np.clip(np.ceil(np.log2(np.sqrt(w[y][r])/s0)),2,top).astype(int) for r in dims[y]}; steps.append([int(v) for r in dims[y] for v in e[r]]); b={}
        for r in dims[y]:
            kk=[k for k in sorted(a) if k[2]==r]; M=np.concatenate([a[k] for k in kk]); q=np.rint(M*2.**e[r]).astype(int); ints.append(q.T.ravel()); q=q/2.**e[r]; i=0
            for k in kk: n=len(a[k]); b[k]=q[i:i+n]; i+=n
        back.append(b)
    v=np.concatenate(ints); z=np.where(v<0,-2*v-1,2*v); assert z.max()<2**24; raw=b''.join((z>>s&255).astype('u1').tobytes() for s in (0,8,16)); best=None
    for strat in (zlib.Z_DEFAULT_STRATEGY,zlib.Z_FILTERED,zlib.Z_HUFFMAN_ONLY):
        c=zlib.compressobj(9,zlib.DEFLATED,15,9,strat); t=c.compress(raw)+c.flush()
        if best is None or len(t)<len(best): best=t
    return base64.b85encode(best).decode(),steps,back,len(v)
S,cps,gs,dims,A=load(sys.argv[1]); H=len(A); D,w=diagonal(dims,A); D=orth(dims,D); text,steps,back,n=pack(dims,D,w,2.**-float(sys.argv[4] if len(sys.argv)>4 else 20)); print(n,'numbers',len(text),'characters, loss %.1e'%loss(dims,D,orth(dims,back),w))
blocks=[[list(k) for k in sorted(a)] for a in D]
d=json.dumps({'dims':[[[q,k] for q,k in e.items()] for e in dims],'blocks':blocks,'steps':steps,'couplings':{e:[[*k,round(float(v),8)] for k,v in zip(cps[e].keys,cps[e].v)] for e in 'tb'},'gates':{e:[[round(float(x),8) for x in v] for v in gs[e]] for e in 'tb'},'tensors':text},separators=(',',':'))
assert "'" not in d and '\\' not in d
wrap=lambda d,n=4000: "''.join((\n"+'\n'.join(repr(d[i:i+n]) for i in range(0,len(d),n))+'\n))'
t=open('head.txt').read()+open('mid.txt').read()+f"UPPER='{sys.argv[2]}'\nDATA="+wrap(d)+"\nif __name__=='__main__': main()\n"; open(sys.argv[3],'w').write(t); print('file',len(t.encode()),'bytes')
