"""fast.py CELL INSTANCE RS OUT: the 136-electron change of this density added to our plain state (teach of fromq.py), with our stored plain samples as the start"""
import sys; sys.path[:0]=['/home/claude/rounds/qmbl-gas-rounds-spin/train']; import os; os.chdir('/home/claude/rounds/qmbl-gas-rounds-spin/train')
from fromq import *
cell,I,R,out=sys.argv[1:5]; N=int(sys.argv[5]) if len(sys.argv)>5 else 256; E0='/home/claude/q15/entries/'; inst=json.load(open(f'/home/claude/qmbl/data/HEG3D/{I}_{R}.json')); t0=time.time()
src=f'{E0}{I}_{R}/params.npz'
if not os.path.exists(src):
    src=f'/home/claude/rounds/plain/{I}_{R}/params.npz'
    if not os.path.exists(src): import subprocess; g=I.split('_'); subprocess.run([sys.executable,'pack.py',f'runs/h{cell}_{R}.npz',f'{g[3]}:{g[4]}',R,os.path.dirname(src)],cwd='/home/claude/q15',check=True)
q=dict(np.load(src)); p,c=plain(q,inst,True); n,rs=c.n,float(inst['params']['rs']); p,off=teach(p,c,rs,f'/home/claude/rounds/w/c136_{R}.npz',f'{E0}fcc_136_P_85_51_{R}/params.npz'); print('made, t %.0f'%(time.time()-t0),flush=True)
X=np.asarray(np.load(f'/home/claude/q15/runs/h{cell}_{R}.npz')['X'],float); x=X[np.random.default_rng(1).permutation(len(X))[:N]] if len(X)>=N else np.resize(X,(N,X.shape[1])); tau=0.0006*rs**2; T=0.01*rs**2
E=Engine(inst,p)
for k in range(24):
    if k in (0,3,8): h=E.means(p,x)[0]; p|={f'h{i}':h[i][:p['e0'].size]+off[f'h{i}'] for i in range(len(p['top']))}; E=Engine(inst,p)
    if k<4: x,l,ac=E.sample(p,x,tau,10,k,drift=0); tau*=np.exp(ac-.45); T=max(T,2*tau)
    else: x,l,ac=E.sample(p,x,T,10,k+100); T*=np.exp(1.5*(ac-.6))
    if k in (3,8,15,23): e=E.energy(p,x)[0]/n*1e6; print(k,'E %.1f +- %.1f median %.1f sd %.1f acc %.2f tau/rs2 %.4f t %.0f'%(e.mean(),e.std()/len(x)**.5,np.median(e),e.std(),ac,T/rs**2,time.time()-t0),flush=True)
np.savez(out+'.tmp.npz',instance=json.dumps(inst),x=x,tau=T,**{'p_'+k:np.asarray(v) for k,v in p.items()})
os.replace(out+'.tmp.npz',out)
