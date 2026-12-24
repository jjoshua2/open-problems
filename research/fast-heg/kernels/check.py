"""check.py PR...: C++ kernel against the entry's own JAX function and the verifier's local kinetic energy."""
import sys,os,time;sys.path.insert(0,'/home/claude/q04/k');sys.argv,A=['x'],sys.argv[1:]
exec(open('/home/claude/q04/bench.py').read().split('for P in sys.argv')[0]);os.chdir('/home/claude/q04')
from par import kernel
for a in A:
    d,inst,M,p=load(a);info,_,_,k=kernel(a);cell=CT.cell_from_instance(inst);n=cell.n;rng=np.random.default_rng(1)
    x=(rng.random((6,n,cell.dim))@cell.A)
    for _ in range(int(os.environ.get('WALK','400'))):  # crude walk to typical configurations
        y=x+rng.normal(size=x.shape)*float(inst['params']['rs'])*.12;l0=k.logpsi(x.reshape(6,-1))[1];l1=k.logpsi(y.reshape(6,-1))[1];acc=np.log(rng.random(6))<2*(l1-l0);x[acc]=y[acc]
    x=x.reshape(6,-1);x[:2]=(rng.random((2,n,cell.dim))@cell.A).reshape(2,-1)
    lp=np.asarray(jax.jit(CT.logpsi_fn(M,p))(x));sg,la=k.logpsi(x);sj=np.sign(np.cos(lp.imag));print(a,info['instance'],'dlog',np.abs(la-lp.real).max(),'sign',np.array_equal(sj,sg),end=' ',flush=True)
    t=time.time();c=0
    while time.time()-t<.4:k.logpsi(x);c+=6
    tl=(time.time()-t)/c;t=time.time();c=0
    while time.time()-t<.4:k.lap(x);c+=6
    te=(time.time()-t)/c;print(f'us/logpsi {tl*1e6:.0f} ms/eloc {te*1e3:.2f} => h/seed {(65536*(n+1)*tl+65536*te)/3600:.2f}',end=' ',flush=True)
    f=jax.jit(CT.kinetic_parts_batched(CT.logpsi_fn(M,p),n*cell.dim,os.environ.get('KM','fwdlap')) if hasattr(CT,'kinetic_parts_batched') else __import__('qrec_verify.molecule',fromlist=['a']).kinetic_parts_batched(CT.logpsi_fn(M,p),n*cell.dim,os.environ.get('KM','revrev')))
    tk,tg=map(np.asarray,f(x));la,lap,g2=k.lap(x);print('dT/T',np.abs(-.5*(lap+g2)/tk.real-1).max(),'dTg',np.abs(.5*g2/tg-1).max(),flush=True)
