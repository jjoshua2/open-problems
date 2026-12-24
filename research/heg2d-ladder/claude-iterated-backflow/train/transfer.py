"""transfer.py SRC RS DST : same state in units of rs; everything that enters the exponent grows as sqrt(rs), the contact term stays exact"""
from vmc import *
s=dict(np.load(sys.argv[1],allow_pickle=True));kw=json.loads(str(s['cfg']));c0=make_cfg(**kw);rs=float(sys.argv[2]);g=np.sqrt(rs/c0.rs);kw['rs']=rs;c=make_cfg(**kw);p={k[2:]:np.asarray(v) for k,v in s.items() if k.startswith('p_')}
r=np.linspace(.02,c.L/2-.01,600);B=np.asarray(radial0(jnp.asarray(r**2),c.L/2,c.K));cut=(1-(r/(c.L/2))**2)**3
def cusp(rs,F,ga): return -ga*rs*F*np.exp(-r/F)*cut
for sp,ga in ((0,1/3),(1,1.)):
    t=g*(cusp(c0.rs,cuspF(c0.rs)[sp],ga)+B@p['u'][sp])-cusp(rs,cuspF(rs)[sp],ga);w=np.sqrt(r*np.clip(r/.8,0,1)**2)
    p['u']=p['u'].copy();p['u'][sp]=np.linalg.solve((B*w[:,None]).T@(B*w[:,None])+1e-5*np.eye(c.K),(B*w[:,None]).T@(t*w));print('pair fit rms',np.sqrt(np.mean((B@p['u'][sp]-t)[r>.8]**2)).round(4),abs(p['u'][sp]).max().round(2))
for k in p:
    if k in('u1','u2','pw') or k[:2]=='uh': p[k]=p[k]*g
s.update({'p_'+k:v for k,v in p.items()});s['cfg']=json.dumps(kw);s['x']=s['x']*rs/c0.rs;s['mc']=float(s['mc'])*(rs/c0.rs)**1.55;s['it']=0;s['prev']=np.zeros(1);np.savez(sys.argv[3],**s)
