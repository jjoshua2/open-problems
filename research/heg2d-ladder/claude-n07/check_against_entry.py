import sys; sys.path.insert(0,'/home/claude/n07'); sys.path.insert(0,'/home/claude/w')
import numpy as np, time, jax, jax.numpy as jnp, importlib
jax.config.update('jax_enable_x64',True)
import eg
for rs in (50,5):
    g=eg.load(rs); g.layer(1.5); st=importlib.import_module(f'state{rs}'); f=st.build(dict(model='HEG2D',lattice='square',params=dict(N_up=57,N_dn=57,rs=float(rs),twist='Gamma')))
    pr={k:jnp.asarray(v) for k,v in np.load(f'/home/claude/w/params{rs}.npz').items()}
    X=eg.start(g,3,1); v=[g.logpsi(x) for x in X]; Y=np.array([a[1] for a in v]); s,l=f(pr,jnp.asarray(Y)); a=np.array([a[0] for a in v]); dl=np.asarray(l)-a
    print(rs,'modes',eg.lib.nmodes(),'logJ',[round(b[2],4) for b in v],'const',dl,'spread',np.ptp(dl), 'disp/rs',np.abs(Y-X).max()/rs)
    x=X[0]; v0,gr=g.grad(x,1.); e=rs*1e-4
    for i in (0,5,150): 
        xp=x.copy();xp[i]+=e;xm=x.copy();xm[i]-=e; print('  grad',gr[i],(g.grad(xp,1.)[0]-g.grad(xm,1.)[0])/(2*e))
    t=time.time(); m=g.measure(X); print('  measure s',time.time()-t); c=g.coef(); E,lp=g.energy(m,c); print('  logpsi via features',lp-a)
    F=jax.jit(lambda Y:f(pr,Y)[1]); l0=float(F(jnp.asarray(Y[:1]))[0]); res=[]
    for h in (rs*4e-3,rs*2e-3):
        lp=[];lm=[]
        for i0 in range(0,228,19):
            D=np.zeros((19,228)); D[np.arange(19),np.arange(i0,i0+19)]=h; lp.append(np.asarray(F(Y[0]+D)));lm.append(np.asarray(F(Y[0]-D)))
        lp=np.concatenate(lp);lm=np.concatenate(lm); res.append(((lp+lm-2*l0).sum()/h**2,(((lp-lm)/(2*h))**2).sum()))
    r=[(4*res[1][k]-res[0][k])/3 for k in (0,1)]
    G=np.einsum('ij,i,j',m['G'][0],c,c); print('  |grad|^2',G,r[1],' lap',m['l'][0]@c,r[0],res, ' E uHa/e',E[0],flush=True)
