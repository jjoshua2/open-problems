"""build.py state.pkl UPPER out.py : writes the proof program for a state of the search"""
import sys,pickle,json,zlib,base64,numpy as np
sys.path.insert(0,'/home/user/lr'); sys.path.insert(0,'/home/user/sq')
S,cps,gs,lay=pickle.load(open(sys.argv[1],'rb')); H=S.W; assert lay==2
dims=[[[int(q),int(k)] for q,k in sorted(S.dims(y).items())] for y in range(H)]; blocks=[]; raw=[]
for y in range(H):
    keys=sorted((s,int(l),int(r)) for s in (0,1) for r,(l,m) in S.AL[y][s].items()); blocks.append([list(k) for k in keys])
    # orthonormal columns first, then rounding
    A={(s,int(l),int(r)):np.asarray(m,np.float64) for s in (0,1) for r,(l,m) in S.AL[y][s].items()}
    for r in {k[2] for k in A}:
        kk=[k for k in sorted(A) if k[2]==r]; M=np.concatenate([A[k] for k in kk]); u,_,v=np.linalg.svd(M,full_matrices=False); M=u@v; i=0
        for k in kk: n=len(A[k]); A[k]=M[i:i+n]; i+=n
    raw+=[np.clip(np.rint(A[k]*2**15),-32767,32767).astype('<i2').ravel() for k in keys]
raw=np.concatenate(raw); z=base64.b85encode(zlib.compress(raw.tobytes(),9)).decode()
D={'dims':dims,'blocks':blocks,'couplings':{e:[[*k,round(float(v),8)] for k,v in zip(cps[e].keys,cps[e].v)] for e in 'tb'},'gates':{e:[[round(float(x),8) for x in v] for v in gs[e]] for e in 'tb'},'tensors':z}
d=json.dumps(D,separators=(',',':')); assert "'" not in d.replace("'",'') and '\\' not in d.replace('\\\\','')
import textwrap
def wrap(d,n=4000): return "''.join((\n"+'\n'.join(repr(d[i:i+n]) for i in range(0,len(d),n))+'\n))'
t=open('head.txt').read()+open('mid.txt').read()+f"UPPER='{sys.argv[2]}'\nDATA="+wrap(d)+"\nif __name__=='__main__': main()\n"
open(sys.argv[3],'w').write(t); print('numbers',len(raw),'data',len(d),'file',len(t.encode()))
