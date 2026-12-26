"""Draw a bridge with both incoherent and coherent support, with no fitted chain weights."""
import numpy as np
from pathlib import Path
import sys,time

def bridge(o):
    v=np.exp(o[...,0]-o[...,0].max(-1,keepdims=True))*o[...,1]
    p=v*v;V=p.sum(-1)
    return p/V[...,None],1+v.sum(-1)**2/(3*V)

def draw(ly,repeat=False,envelope=False):
    from sampler import State,load
    from direct_draw import rotate,get_o,propagate
    assert not repeat or ly==16
    if repeat and envelope:raise ValueError('choose one protocol')
    tag="newenv" if envelope else ("rep" if repeat else "bridge")
    if not __debug__:raise RuntimeError('Assertions required')
    seed=68777 if repeat else {16:68261,32:68267}[ly]
    if envelope:seed={16:84061,32:84067}[ly]
    burn=192 if repeat or envelope else 96
    target=Path(f'{tag}{ly}_draws.npz')
    if target.exists():raise FileExistsError(target)
    start=time.perf_counter()
    n=40;w=np.ones(8)
    st=State(load(ly));gen=np.random.default_rng(seed)
    x=np.zeros((n,st.L),np.int8)
    for row in x:
        for spin in (1,2):row[gen.choice(st.L,st.N//2,replace=False)] +=spin
    rng=gen.bit_generator.random_raw((n,4))
    z,logs,info=propagate(st,x,rng,256)
    j=gen.integers(8,size=n)
    x=rotate(z,-j);o=get_o(st,x,w)
    rows=np.arange(n)
    error=abs(logs-o[rows,j,0]).max()
    assert error<1.e-6 and np.all(rotate(x,j)==z)
    print('warmup',ly,n,info,'log discrepancy',error,'elapsed',time.perf_counter()-start,flush=True)
    X=[];O=[];acc=[];diag=[];phases=[]
    for step in range(burn+80):
        p,rx=bridge(o)
        assert np.all((rx>=1)&(rx<=1+8/3+1.e-12))
        j=(p.cumsum(-1)<gen.random(n)[:,None]).sum(-1)
        z,logs,inf=propagate(st,rotate(x,j),rng,2)
        y=rotate(z,-j);b=get_o(st,y,w)
        drift=abs(logs-b[rows,j,0]).max()
        if drift>1.e-6:raise ArithmeticError((step,drift))
        _,ry=bridge(b)
        assert np.all((ry>=1)&(ry<=1+8/3+1.e-12))
        choose=gen.random(n)*rx<ry
        o[choose]=b[choose];x[choose]=y[choose]
        acc.append(choose);diag.append([*inf,drift]);phases.append(j)
        if step>=burn:
            X.append(x.copy());O.append(o.copy())
        if (step+1)%16==0:
            print('step',step+1,'accept',round(np.mean(acc[-16:]),6),'log discrepancy',np.max(diag,axis=0)[-1],
                  'elapsed',round(time.perf_counter()-start,1),flush=True)
    np.savez_compressed(target,X=np.array(X),o=np.array(O),seed=seed,
                        accept=np.array(acc),phase=np.array(phases,dtype=np.int8),
                        diag=np.array(diag),warmup=info,initial_err=error)
    print('saved',ly,len(X)*n,flush=True)

if __name__=='__main__':draw(int(sys.argv[1]),"--repeat" in sys.argv,"--envelope" in sys.argv)
