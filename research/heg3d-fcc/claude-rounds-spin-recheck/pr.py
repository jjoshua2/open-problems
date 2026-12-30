# python pr.py BUILD CELL... : log|psi|, sign, local energy on 4 last positions of the published run and 4 uniform ones; BUILD rold|rnew|jax
import sys,time,numpy as np
kind,names=sys.argv[1],sys.argv[2:]; root='/home/claude/'+(kind if kind!='jax' else 'rold')+'/qmbl-gas-rounds-spin'; sys.path[:0]=[root+'/train',root]
from engine import Engine
C={'140':(105,35),'184a':(115,69),'188':(141,47),'244':(183,61),'274':(137,137)}
for nm in names:
    c,rs=nm.split('_'); rs=int(rs); u,d=C[c]; n=u+d; inst=dict(model='HEG3D',lattice='fcc',n_sites=n,boundary='P',params=dict(N_up=u,N_dn=d,rs=rs,twist='Gamma')); p=dict(np.load(f'/home/claude/rq/research/heg3d-fcc/claude-q15-rounds/states/fcc_{n}_P_{u}_{d}_{rs}/params.npz')); L=(4*np.pi/3*n*rs**3/2)**(1/3)
    A=np.array([[0,1,1],[1,0,1],[1,1,0]],float)*L; x=np.concatenate([np.load(f'/mnt/project-files/heg3d-fcc-checks/rounds-last-positions/o{c}_{rs}.json.ck.npz')['x'][:4],(np.random.default_rng(62943).random((4,n,3))@A).reshape(4,-1)]); t=time.time()
    if kind=='jax':
        import jax; jax.config.update('jax_enable_x64',True); import state; sg,la=jax.jit(state.build(inst))(p,x); o=dict(la=np.asarray(la),sg=np.asarray(sg))
    else: E=Engine(inst,p,'double'); la,sg,_,_=E.run(p,x); o=dict(la=la,sg=sg,e=E.energy(p,x)[0]/n*1e6)
    np.savez(f'runs/pr_{kind}_{nm}.npz',**o); print(kind,nm,f'{time.time()-t:.1f}s',flush=True)
