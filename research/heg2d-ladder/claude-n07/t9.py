import eg,numpy as np,time
g=eg.load(5); g.layer(1.5); c=g.coef(); r=np.random.default_rng(1); c[eg.NL:]=.05*r.normal(size=78); eta=np.array([g.q['eta_par'],g.q['eta_anti']]); eg.setcoef(g,c,eta); X=eg.start(g,8,2); g.hmc(X,20,8,.02,1)
t=time.time(); dE,dl,m=eg.eta_derivs(g,X,c,eta); print('s',time.time()-t); print('O check',np.abs(dl-m['oe']).max(),np.abs(m['oe']).max())
print('base var', np.abs(m['var'][:,-1,0]-m['h'][:,0]).max(),np.abs(m['var'][:,-1,1]-m['l'][:,0]).max(),np.abs(m['var'][:,-1,2]-m['G'][:,0,0]).max())
sc=np.tile(eg.etascale(g),2); 
for j in (0,3,9):
    z=[]
    for s in (1,-1): e=np.r_[eta[0],eta[1]]+s*2e-3*sc*np.eye(16)[j]; eg.setcoef(g,c,e.reshape(2,8)); z.append(g.energy(g.measure(X),c)[0])
    print(j,((z[0]-z[1])/4e-3)[:3],dE[:3,j])
