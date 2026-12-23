import sys,time,numpy as np,jax; jax.config.update('jax_enable_x64',True); sys.path.insert(0,'/home/claude/ext-verifier')
import heg
from qrec_verify import continuum as C
F='/mnt/project-files/heg3d-cubes-q14/runs/b114_10.npz'
for lat,n,rs,pick in (('sc',(57,57),10.,(None,None)),('fcc',(65,65),50.,(None,None)),('fcc',(65,0),30.,(None,None)),('fcc',(27,15),30.,(None,None)),('fcc',(85,51),30.,(range(10),None))):
    g=heg.Gas(n,rs,lat=lat,pick=pick); r=np.random.default_rng(1); th=heg.transfer(g,F); th[g.lab=='ps']=.01*r.normal(size=(g.lab=='ps').sum()); g.set(th); N=g.n; cell=C.make_cell(3,lat,*n,rs); assert abs(cell.A-g.A).max()<1e-9*rs
    X=g.uniform(3,3); x=X[0]; l,gr=g.grad(x); h=1e-4*rs; fd=[]; idx=r.choice(3*N,12)
    for a in idx: y=x.copy(); y[a]+=h; p=g.grad(y)[0]; y[a]-=2*h; fd.append((p-g.grad(y)[0])/2/h)
    lap=0
    for a in range(3*N): y=x.copy(); y[a]+=h; p=g.grad(y)[1][a]; y[a]-=2*h; lap+=(p-g.grad(y)[1][a])/2/h
    m=g.measure(X); o=(-2*N*1e-6*m['Kl'][0])-gr@gr; O=m['O'][0]; e=[]
    for a in range(len(th)): d=1e-6*max(1e-2,abs(th[a])); q=th.copy(); q[a]+=d; g.set(q); p=g.grad(x)[0]; q[a]-=2*d; g.set(q); e.append((p-g.grad(x)[0])/2/d-O[a])
    g.set(th); ew=C.Ewald.build(cell.A).energy_fn(N); v=np.array([float(ew(jax.numpy.asarray(q))) for q in X]); y=x.reshape(-1,3).copy(); y[3]+=g.A[1]; tr=g.grad(y.ravel())[0]-l
    print(lat,n,'free',len(th),'grad',abs(np.array(fd)-gr[idx]).max()/abs(gr).max(),'lap',lap/o-1,'feat',np.max(np.abs(e)/(1+np.abs(O))),'V',abs(m['V']*N/1e6/v-1).max(),'translate',tr,flush=True)
    # min image against brute force
    s=r.uniform(size=(2000,3))@g.A
g=heg.Gas((65,65),50.); X=g.start(64,5); g.set(heg.transfer(g,F)); t=time.time(); g.measure(X); a=time.time()-t; t=time.time(); g.hmc(X,2,5,.05*50,1); print('ms measure',a/64e-3,'grad',(time.time()-t)/64/11*1e3)
