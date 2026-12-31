"""Separate evaluation of the square-lattice state from the words of README.md alone, for a small random strip but with the entry's own couplings and gates: every one of the 48 bonds of a cell
of two strips and two columns, X strip and Y strip treated separately (the program uses one table for both), complex arithmetic, no sharing between patterns.
python test_whole.py run.py SEED p: the program (20 s); ... t, b or i: own code for the bonds at the top seam (75 s), at the bottom seam (70 s), off the edge rows (1 s);
... sum: compares them. Results go to the folder OUT (default: the current one)."""
import os,sys,time,json,itertools,importlib.util
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'): os.environ[v]='1'
import numpy as np; t0=time.time(); say=lambda *a: print(f'{time.time()-t0:6.1f}s',*a,flush=True)
sp=importlib.util.spec_from_file_location('prog',sys.argv[1]); P=importlib.util.module_from_spec(sp); sp.loader.exec_module(P); seed=int(sys.argv[2]); part=sys.argv[3]; H=6; R=6; file=lambda q: os.path.join(os.environ.get('OUT','.'),f'square_{seed}_{q}.json')
if part=='sum':
    e0,et,eb,e=json.load(open(file('p'))); own={q:json.load(open(file(q))) for q in 'itb'}; assert sum(v[0] for v in own.values())==48; mine=sum(v[1] for v in own.values())/24
    print('sums off the edge rows, top seam, bottom seam: program %.13f %.13f %.13f, own code %.13f %.13f %.13f'%(4*e0,et,eb,*[own[q][1] for q in 'itb'])); print('per site: program %.14f, own code %.14f'%(e,mine)); assert abs(e-mine)<1e-12; sys.exit()
_,cps,gates=P.read(); D=json.loads(P.DATA); rng=np.random.default_rng(seed); even=[[-2,1],[0,2],[2,1]]; odd=[[-1,2],[1,2]]; dims=[odd if y%2==0 else even for y in range(H)]; A=[]
for y in range(H):
    l,r=dict(dims[y-1]),dict(dims[y]); a={}
    for q in l:
        for s in (0,1):
            c=(q+(1-2*s)*(-1)**y)*(-1 if y==H-1 else 1)
            if c in r: a[s,q,c]=rng.normal(size=(l[q],r[c]))*(1. if s==0 else .45)          # more up than down, as in the entry
    A.append(a)
P.RESET=1e-11; st=P.Strip(dims,A)          # resets so rare that both codes agree to all digits wherever they start
if part=='p':
    P.say=say; e0,d0=P.inside(st,cps); et,dt=P.seam(st,cps,'t',gates['t']); eb,db=P.seam(st,cps,'b',gates['b']); say('program: off the edge rows %.14f, top seam %.14f, bottom seam %.14f, per site %.14f'%(e0,et,eb,(e0+(et+eb)/4)/H)); json.dump([e0,et,eb,(e0+(et+eb)/4)/H],open(file('p'),'w')); sys.exit()
B=[]
for y in range(H):
    b=np.zeros((2,st.D[y-1],st.D[y]))
    for s in (0,1):
        for o,i,m,_ in st.B[y,1][s][0]: b[s][o,i]=m
    B.append(b); assert np.abs(sum(x.T@x for x in b)-np.eye(st.D[y])).max()<1e-13
rho=np.eye(st.D[-1])/st.D[-1]; p=P.RESET
for it in range(3000):
    q=rho
    for b in B[::-1]: q=sum(x@q@x.T for x in b)
    q=(1-p)*q+p*np.eye(len(q))/len(q); d=np.abs(q-rho).max(); rho=q
# ---- lattice: site (x,Y), strip k = Y // 6; odd strips are upside down; even strips are X strips
strip=lambda s: s[1]//H; mps_row=lambda s: s[1]%H if strip(s)%2==0 else H-1-s[1]%H
def theta(i,j):
    """coupling exp(-i theta X_i Y_j) of a site i of an X strip and a site j of a Y strip"""
    ki,kj=strip(i),strip(j); assert ki%2==0 and kj%2==1
    if abs(ki-kj)!=1 or abs(i[0]-j[0])>R: return 0.
    low=min(ki,kj); table={(d,a,b):v for d,a,b,v in D['couplings']['t' if low%2==0 else 'b']}; dist=lambda s: H-1-s[1]%H if strip(s)==low else s[1]%H; a,b=dist(i),dist(j); d=abs(i[0]-j[0]); v=table.get((d,min(a,b),max(a,b)),0.); return v if a<=b else v*(-1)**(d+a+b)
from functools import lru_cache
theta=lru_cache(None)(theta)
def string(k,opens,flips,pats):
    """F[p; s, s'] = <s| Tr_rest( state of strip k x prod_j exp(-i phi_j O_j) ) |s'> with phi_j = 2 sum_f theta(f,j) d_f, O = X on X strips, Y on Y strips, over the sites j of the strip that are not open"""
    x_strip=k%2==0; xs=[s[0] for s in opens+flips]; cols=range(min(xs)-R,max(xs)+R+1); Pn=len(pats); E=np.repeat(rho[:,None,None,:].astype(complex),Pn,1); names=[]      # [left state, pattern, open spins, right state (bra)]
    O=np.array([[0,1],[1,0]],complex) if x_strip else np.array([[0,-1j],[1j,0]])
    first=min([s[0] for s in opens]+[max(cols)+1])
    def turn(s): phi=2*sum((theta(f,s) if not x_strip else theta(s,f))*pats[:,i] for i,f in enumerate(flips)) if flips else 0.; phi=np.zeros(Pn)+phi; return np.cos(phi)[:,None,None]*np.eye(2)-1j*np.sin(phi)[:,None,None]*O      # Tr(rho M) = sum M[u,t] rho[t,u]
    left=np.repeat(np.eye(B[0].shape[1],dtype=complex)[None],Pn,0)          # [pattern, ket, bra] of everything to the left of the open sites
    for x in [x for x in cols if x<first]:
        for r in range(H): b=B[r]; M=turn((x,k*H+(r if k%2==0 else H-1-r))); left=sum(M[:,u,t][:,None,None]*(b[t].T@left@b[u]) for t in (0,1) for u in (0,1))
    for x in reversed([x for x in cols if x>=first]):
        for r in reversed(range(H)):
            s=(x,k*H+(r if k%2==0 else H-1-r)); b=B[r]
            L=[np.tensordot(b[t],E,(1,0)) for t in (0,1)]
            if s in opens: E=np.stack([L[t]@b[u].T for t in (0,1) for u in (0,1)],2); E=E.reshape(E.shape[0],Pn,-1,E.shape[-1]); names.insert(0,s); continue
            M=turn(s)
            E=sum((M[:,u,0][None,:,None,None]*L[0]+M[:,u,1][None,:,None,None]*L[1])@b[u].T for u in (0,1))
    F=np.einsum('apob,pab->po',E,left); n=len(opens); F=F.reshape([Pn]+[2,2]*n); order=[names.index(s) for s in opens]; return F.transpose([0]+[1+2*q for q in order]+[2+2*q for q in order]).reshape(Pn,2**n,2**n)
def kron(l):
    r=np.ones((1,1))
    for m in l: r=np.kron(r,m)
    return r
VX=np.array([[1,1],[1,-1]])/2**.5; VY=np.array([[1,1],[1j,-1j]])/2**.5          # columns: eigenvectors +1, -1
def density(K):
    """density matrix of the sites K after the couplings, Z basis, in the order C (X strip), C2 (Y strip)"""
    C=[s for s in K if strip(s)%2==0]; C2=[s for s in K if strip(s)%2==1]; n1,n2=len(C),len(C2); ks={strip(s) for s in C}|{strip(s) for s in C2}; assert len({strip(s) for s in C})<2 and len({strip(s) for s in C2})<2
    A_=np.array(list(itertools.product((1,-1),repeat=n1))).reshape(2**n1,n1); B_=np.array(list(itertools.product((1,-1),repeat=n2))).reshape(2**n2,n2)
    P1=np.array(list(itertools.product((-1,0,1),repeat=n1))).reshape(3**n1,n1); P2=np.array(list(itertools.product((-1,0,1),repeat=n2))).reshape(3**n2,n2); num=lambda d: sum((d[...,i]+1)*3**(d.shape[-1]-1-i) for i in range(d.shape[-1])) if d.shape[-1] else np.zeros(d.shape[:-1],int)
    ca=num((A_[:,None]-A_[None])//2); cb=num((B_[:,None]-B_[None])//2)
    def chunks(k,o,f,pats): return np.concatenate([string(k,o,f,pats[i:i+81]) for i in range(0,len(pats),81)])
    f1=np.ones((3**n2,1,1),complex); f2=np.ones((3**n1,1,1),complex); far1=np.ones(3**n1,complex); far2=np.ones(3**n2,complex)
    if C: f1=chunks(strip(C[0]),C,C2,P2); V=kron([VX]*n1); f1=V.conj().T@f1@V
    if C2: f2=chunks(strip(C2[0]),C2,C,P1); V=kron([VY]*n2); f2=V.conj().T@f2@V
    if C:
        for k in (strip(C[0])-1,strip(C[0])+1):
            if k not in ks: far1=far1*chunks(k,[],C,P1)[:,0,0]
    if C2:
        for k in (strip(C2[0])-1,strip(C2[0])+1):
            if k not in ks: far2=far2*chunks(k,[],C2,P2)[:,0,0]
    th=np.array([[theta(i,j) for j in C2] for i in C]).reshape(n1,n2); ph=np.exp(-1j*(A_@th@B_.T))          # [a,b]
    M=f1[cb].transpose(2,0,3,1)*f2[ca].transpose(0,2,1,3)*(far1[ca][:,None,:,None]*far2[cb][None,:,None,:])*(ph[:,:,None,None]*ph.conj()[None,None])          # [a,b;a',b']
    M=M.reshape(2**(n1+n2),-1); V=np.kron(kron([VX]*n1),kron([VY]*n2)) if n1+n2<9 else None
    if V is not None: M=V@M@V.conj().T
    else:
        for q in range(n1+n2):
            v=VX if q<n1 else VY; a=2**q; M=np.einsum('st,atbz->asbz',v,M.reshape(a,2,-1,2**(n1+n2)),optimize=True).reshape(2**(n1+n2),-1); M=np.einsum('st,zatb->zasb',v.conj(),M.reshape(2**(n1+n2),a,2,-1),optimize=True).reshape(2**(n1+n2),-1)
    assert abs(np.trace(M)-1)<1e-7,np.trace(M); return M,C+C2
def quads(k,layer,cols):
    """sites of the small gates of a layer (1 or 2) at the seam above strip k: X strip x, x+1, Y strip x, x+1"""
    lo,up=k*H+H-1,k*H+H; X,Y=(lo,up) if k%2==0 else (up,lo); return [[(x,X),(x+1,X),(x,Y),(x+1,Y)] for x in range(cols[0]-3,cols[1]+4) if x%2==layer-1]
def conj(M,G,w,n):
    k=len(w); t=M.reshape([2]*(2*n)); g=G.reshape([2]*(2*k)); t=np.moveaxis(np.tensordot(g,t,(range(k,2*k),w)),range(k),w); w2=[n+i for i in w]; return np.moveaxis(np.tensordot(g,t,(range(k,2*k),w2)),range(k),w2).reshape(2**n,2**n)
hh=(-np.kron([[0,1],[1,0]],[[0,1],[1,0]])+np.kron([[0,-1j],[1j,0]],[[0,-1j],[1j,0]])-np.kron([[1,0],[0,-1]],[[1,0],[0,-1]]))/4
def measure(M,n,i,j):
    t=M.reshape([2]*(2*n)); l=list(range(2*n))
    for q in range(n):
        if q not in (i,j): l[n+q]=l[q]
    return float(np.einsum(np.ascontiguousarray(np.einsum(t,l,[l[i],l[j],l[n+i],l[n+j]])).reshape(4,4),[0,1],hh,[1,0],[]).real)
cell=[((x,y),q) for x in (0,1) for y in range(2*H) for q in ((x+1,y),(x,y+1))]; assert len(set(cell))==48; tot=0.; count=0; memo={}; todo=[]
for b in cell:
    edge=[s for s in b if s[1]%H in (0,H-1)]; seams={s[1]//H if s[1]%H==H-1 else s[1]//H-1 for s in edge}; assert len(seams)<2; name='i' if not edge else 't' if min(seams)%2==0 else 'b'
    if name!=part: continue
    K=set(b); used=[]
    if edge:
        k=min(seams); xs=[s[0] for s in b]
        for layer in (2,1): g=[q for q in quads(k,layer,(min(xs)-2,max(xs)+2)) if K&set(q)]; used.append((layer,g)); K|={s for q in g for s in q}
    todo.append((tuple(sorted(K)),used,b))
for key,used,b in sorted(todo,key=lambda z:(len(z[0]),z[0])):
    if key not in memo:
        memo.clear(); M,o=density(list(key)); n=len(o)
        for layer,g in reversed(used):
            for q in g: M=conj(M,gates[part][layer-1][0],[o.index(s) for s in q],n)
        memo[key]=(M,o)
    M,o=memo[key]; e=measure(M,len(o),o.index(b[0]),o.index(b[1])); tot+=e; count+=1; say(b,len(o),'spins in the cone: %.13f'%e)
say(f'own code, part {part}: {count} bonds, sum {tot:.14f}'); json.dump([count,tot],open(file(part),'w'))
