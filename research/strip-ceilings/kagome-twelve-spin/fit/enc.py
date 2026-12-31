import sys; from kg12 import *; import math,lzma,base64; from su2 import cg; torch.set_num_threads(1); ROWS=4
def getp(L,O,G0):
    r=torch.outer(O['l1'],O['u1']).double(); X=torch.zeros(4096*4096,dtype=T64); X[IDX.reshape(-1)]=r.reshape(-1); X=X.reshape(4096,4096); p={}; R={}
    for j,(J,v) in enumerate(TS12):
        k=(12-J)//2; p[J]=sum((lambda y,s: y.T@X[s][:,s]@y)(v[a][SEC[k+a]],SEC[k+a]) for a in range(J+1)).numpy(); y=v[0][SEC[k]]; R[J]=(y.T@torch.as_tensor(G0[k]).double()@y).numpy()
    return R,p
exec(open('run12/trusted1.txt').read().replace('n=6*ROWS; H=ROWS','n=6*ROWS; H=ROWS')); exec(open('store.py').read())
if __name__=='__main__':
    st,g,lams=sys.argv[1],sys.argv[2],list(map(float,sys.argv[3].split(','))); z=pickle.load(open(st,'rb')); S=z[0]; L=Seam12(4); assert [tuple(s) for s in L.sites]==[tuple(s) for s in BLOCK],(L.sites,BLOCK); E=L.values(S.AL); O=L.dens(E); G0=torch.load(g) if g!='-' else z[1]; G0=[torch.as_tensor(x).float() for x in G0]; print('energy %.7f'%((float(L.energy(O,G0))+L.pl)/L.n),flush=True); R,p=getp(L,O,G0)
    t=open('run12/tail.txt').read(); a=t.index('def gate():'); b=t.index('def search():'); code=t[a:b]; DOWN=np.array([bin(k).count('1') for k in range(4096)]); SECTOR=[np.flatnonzero(DOWN==k) for k in range(13)]
    for lam in lams:
        GATE,lc=encode(R,p,lam); exec(code.replace('@LC@',str(lc))); open(f'gate_{lam}.txt','w').write(str(lc)+GATE); t0=time.time(); G=gate(); print('gate() takes %.1f'%(time.time()-t0),lam,'bytes',len(GATE),'energy %.7f'%((float(L.energy(O,[torch.tensor(g.copy()).float() for g in G]))+L.pl)/L.n),flush=True)
