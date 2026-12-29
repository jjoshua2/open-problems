from pathlib import Path
import shutil
for u in ('8','4'):
    p=Path('diag'+u)
    p.mkdir(exist_ok=True)
    for name in ('prf.cpp','host_state.py','cbf.cpp','state.npz'):
        shutil.copyfile(Path(u)/name,p/name)
    (p/'host.cpp').write_text((Path(u)/'host.cpp').read_text()+'\n'+Path('response.cpp').read_text())
s=Path('draw_hub.py').read_text().split('f=np.zeros((n,w))')[0]
s=s.replace('path=Path(str(u))',"path=Path('diag'+str(u))")
lo,hi=s.index('ret=lib.wrun'),s.index('f=np.zeros') if 'f=np.zeros' in s else len(s)
s=s[:lo]+'''if seed<15910:
    parent=np.load(f'{u}-{seed}.npz')
    x=np.ascontiguousarray(parent['x'])
    info[:]=np.nan
else:
'''+''.join('    '+x+'\n' for x in s[lo:hi].splitlines())
s+='''
from gradient import features
n=len(x)
f=np.zeros((n,10))
h=np.zeros_like(f)
e=np.empty(n)
ret=lib.wdiag(*pars,P(d['coef'],float),D(float(d['c0'])),C(n),P(x),P(f),P(h),P(e))
assert ret==0 and np.isfinite(h).all()
names=['freeH','hh2','d-m2','h-m2','dd3','D','M','dh1','freeD','qstag2']
ref=features(x,np.ones(len(x)))
np.testing.assert_array_equal(f,np.stack([ref[k] for k in names],axis=1))
err=None
if seed<15910 or count<32:
    err=float(np.max(np.abs(e-(parent['el'] if seed<15910 else el.T.ravel()))))
    assert err<.001,err
stats=dict(U=u,chains=chains,count=count,thin=2,burn=burn,seed=seed,
           energy_error=err,cpu=time.process_time()-start,names=names,
           sha256=hashlib.sha256((path/'state.npz').read_bytes()).hexdigest())
if seed>=15910:stats.update(accept=info[0],drift=info[1])
print('diag',stats,e.mean()/L,flush=True)
np.savez(f'diag{u}-{seed}.npz',f=f,h=h,el=e,x=x,info=json.dumps(stats))
'''
Path('draw_diag.py').write_text(s)
