import sys,glob,re,numpy as np
np.set_printoptions(linewidth=200,suppress=True,precision=1)
def cellof(n,rs): A=np.array([[0,1,1],[1,0,1],[1,1,0]],float)*(4*np.pi/3*n*rs**3/2)**(1/3); return A,np.linalg.inv(A),np.array([[i,j,k] for i in(-1,0,1) for j in(-1,0,1) for k in(-1,0,1)])@A
def D(x,u,n,rs):
    A,Ai,S=cellof(n,rs); iu=np.triu_indices(n,1); sp=np.arange(n)<u; same=(sp[:,None]==sp[None])[iu]; o=[]
    for r in x.reshape(-1,n,3):
        d=(r[:,None]-r[None])[iu]; d=d-np.round(d@Ai)@A; q=np.linalg.norm(d,axis=1); m=np.where(q<4*rs)[0]; near=np.min([np.linalg.norm(d[m]+v,axis=1) for v in S],0)<2*rs; o.append(float((near&~same[m]).sum())-(near&same[m]).sum())
    return np.array(o)
if __name__=='__main__':
    for f in sorted(glob.glob('/home/claude/q15/runs/v_*.ck.npz'))[int(sys.argv[1])::int(sys.argv[2])]:
        n,rs,s=re.search(r'v_(\d+)_(\d+)_s(\d)',f).groups(); n,rs=int(n),int(rs); u={232:145,274:137}[n]; z=np.load(f); c=z['s_c']; e=z['s_e']; T=int(np.sum(np.abs(c).sum((1,2,3))>0)); 
        if T==0: print(n,rs,s,'no records'); continue
        t=np.unique(np.linspace(0,T-1,4).astype(int)); d=np.array([D(c[k,::2,0],u,n,rs) for k in t]); X=D(np.load(f'/home/claude/q15/runs/h{n}_{rs}.npz')['X'][:64],u,n,rs)
        print(n,rs,'run',s,'records',T,'| training positions %.1f | along the run'%X.mean(),d.mean(1),'+- %.1f'%(d.std()/8),'persistence first-last %.2f'%np.corrcoef(d[0],d[-1])[0,1],'spread %.1f'%d.std(),flush=True)
