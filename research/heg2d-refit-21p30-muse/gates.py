import numpy as np, importlib.util, model as M
theta=np.load('round5-next.npz')['theta']; z=np.load('params38.npz')
params=dict(u_par=theta[:8],u_anti=z['u_anti'],eta_par=theta[8:16],eta_anti=z['eta_anti'],
            p=theta[16:20],c3=theta[20:35],tcap=np.array(0.5))
np.savez('entry/params.npz',**params)
spec=importlib.util.spec_from_file_location('entry_state','entry/state.py'); mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
inst={'model':'HEG2D','lattice':'square','params':{'N_up':21,'N_dn':0,'rs':30.0,'twist':'Gamma'}}
fn=mod.build(inst)
bank=np.load('confirm-bank.npz')['bank']; X=bank.reshape(-1,42)[:256]
s1,l1=fn(params,X); l2=M.batch_logabs(theta,X)
print('parity max |dlogabs|',np.max(np.abs(np.array(l1)-np.array(l2))),'signs',np.unique(np.array(s1)))
# periodicity / translation / antisymmetry
rng=np.random.default_rng(3); x=X[0].copy()
for name,xx in [('period',x+np.tile([M.L,0],21)),('translate',x+np.tile([17.3,-9.1],21))]:
    print(name,float(M.logabs(theta,xx))-float(M.logabs(theta,x)))
xx=x.copy(); r=xx.reshape(21,2); r[[0,1]]=r[[1,0]]
print('swap dlogabs',float(M.logabs(theta,xx))-float(M.logabs(theta,x)),'sign flip',float(M.sign_logabs(theta,xx))/float(M.sign_logabs(theta,x)))
# crowded starts: tight cluster + uniform, logabs vs ordinary
clus=[]
for i in range(32):
    r=np.vstack([rng.normal(0,2.0,(20,2))+M.L/2,rng.uniform(0,M.L,(1,2))]); clus.append(r.ravel())
clus=np.array(clus); print('cluster logabs mean/max',np.array(M.batch_logabs(theta,clus)).mean(),np.array(M.batch_logabs(theta,clus)).max(),'ordinary mean',np.array(l2).mean())
for c in (0.98,0.9,0.7,0.5):
    # squeeze about centroid (min image approx via raw coords mod L)
    Xc=X[:64].reshape(-1,21,2); cen=Xc.mean(1,keepdims=True); Xs=(cen+c*(Xc-cen)).reshape(-1,42)
    B=2*(np.array(M.batch_logabs(theta,Xs))-np.array(M.batch_logabs(theta,X[:64])))+2*21*np.log(c)
    print('squeeze c',c,'B mean/max',B.mean(),B.max())
# cusp slope numeric: u'(0)
free=theta[:8]; coeff=M._ucoeff(free,1/3)
# u(r)=(r-Lc)^3 * sum a_l r^l ; u'(0)=3 Lc^2 a0 - Lc^3 a1 ... sign check via FD on poly
for h in (1e-3,1e-4):
    print('cusp fd h',h,(float(M._poly(h,coeff))-float(M._poly(0.0,coeff)))/h)
print('params saved entry/params.npz')
