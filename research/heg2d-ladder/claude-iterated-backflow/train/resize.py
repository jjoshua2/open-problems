"""resize.py SRC.npz NUP0 NDN0 RS NUP NDN K DST : carries a trained state to another number of electrons at the same density.
Every radial function is refitted as the same function of r/rs in the new cell's basis (other cutoff, K functions); plane-wave terms are read off as functions of the wave number."""
from vmc import *
a=sys.argv;q=dict(np.load(a[1],allow_pickle=True));q={k[2:] if k.startswith('p_') else k:np.asarray(v) for k,v in q.items() if k.startswith('p_') or '_' not in k and k not in('cfg','x','it','key','prev','mc','avg','keys')}
rs=float(a[4]);L_=sum(k.startswith('ws') for k in q);npw=len(q['pw']);c0=make_cfg(int(a[2]),int(a[3]),rs,K=q['u'].shape[1],layers=L_,npw=npw);kw=dict(nup=int(a[5]),ndn=int(a[6]),rs=rs,K=int(a[7]),layers=L_,npw=npw);c=make_cfg(**kw)
r=np.linspace(.01,c.L/2,800);w=np.sqrt(r+.02)
def bas(cc): b=np.asarray(radial0(jnp.asarray(r**2),cc.L/2,cc.K));return np.where(r[:,None]<cc.L/2,b,0.)
B0,B=bas(c0),bas(c);A=B*w[:,None];S=np.linalg.solve(A.T@A+1e-6*np.eye(c.K),A.T*w[None])      # least squares, small ridge
cut=lambda cc:np.where(r<cc.L/2,(1-(r/(cc.L/2))**2)**3,0.);p=init_params(c,0)
for k in p:
    v=q[k]
    if k in('u','u1','u2') or k[:3]=='eta' or k[:2] in('ws','wv','wt'):
        v=np.asarray(v);n=np.empty(p[k].shape)
        for sp in (0,1):
            t=B0@v[sp]
            if k=='u': F=cuspF(rs)[sp];ga=(1/3,1.)[sp];t=t-ga*rs*F*np.exp(-r/F)*(cut(c0)-cut(c))
            n[sp]=S@t
            e=np.sqrt(np.mean((B@n[sp]-t)**2)/np.mean(t**2)) if np.any(t) else 0
            if e>.02: print(k,sp,'relative misfit %.3f'%e,'max weight %.2f'%abs(n[sp]).max())
        p[k]=n
    elif k in('pw','pwb'):
        g=lambda cc:np.unique(np.round((np.asarray(shells(cc.L,npw)[0])**2).sum(1),9));g0,g1=g(c0),g(c);sl=np.log(v[0]/v[1])/np.log(g0[0]/g0[1])
        p[k]=np.where(g1<g0[0],v[0]*(g1/g0[0])**sl,np.interp(g1,g0,v));print(k,v.round(3),'->',p[k].round(3))
    else: assert p[k].shape==v.shape,k;p[k]=np.asarray(v)
np.savez(a[8],cfg=json.dumps(kw),x=start_walkers(c,4096,1),it=0,key=np.asarray(jax.random.PRNGKey(5)),prev=np.zeros(1),mc=1.08,avg=np.zeros(1),keys=np.array(sorted(p)),**{'p_'+k:v for k,v in p.items()})
