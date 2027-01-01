# SPDX-License-Identifier: Apache-2.0
"""Reproduce the failed 128-burn control without accepting a signed energy."""
from longer import CrystalHalf,cfg,init,paths,measure,write,DATA,np,checks,_motion
from inspect12 import anchors
from bridge import shifts,log_gaussian
from bounded import MASS

def run():
    s=CrystalHalf(1)
    c=cfg(s,1,True)
    c.update(burn=128,count=32)
    assert c['seed']==95680111 and c['shift']==95980111
    init(s,c)
    x,info=paths(s,c)
    try:
        measure(s,c,x)
    except AssertionError as exc:
        f=exc.__traceback__
        frames=[]
        y=None
        while f:
            frame=f.tb_frame
            frames.append([frame.f_code.co_name,f.tb_lineno])
            if frame.f_code is measure.__code__:
                y=frame.f_locals['y'].copy()
            f=f.tb_next
        assert frames[-1][0]=='ratios' and y.shape==(8,32,10)
    else:
        raise AssertionError('Expected the historical sign-denominator failure')
    z,error=anchors(s,x,y,c)
    a,h=shifts(s.parent,256,c['shift'])
    mid=x.reshape(256,128,2)-a[:,None,None]*h[:,None,:]/2
    l,r=[s.parent.ev(mid+b*h[:,None,:]/2,1) for b in (-1,1)]
    w=y[:,:,0]
    assert np.array_equal((l[:,1]*r[:,1]).reshape(w.shape),np.sign(w))
    def sums(v):
        u=v[::2].sum(1)
        return dict(sum=v.sum(),perChain=v.sum(1),neg=(v<0).sum(1),uniformOmit=u.sum()-u,
                    sign=v.sum()/abs(v).sum(),uniformSign=u.sum()/abs(v[::2]).sum(),
                    maxFrac=abs(v).max()/abs(v.sum()))
    shared=sums(w)
    assert min(shared['uniformOmit'])<=0
    print(frames,shared,flush=True)
    print('order',y[:,:,7].mean(1))
    write(DATA/'failed-control.json',dict(cfg=c,frames=frames,anchorError=error,shared=shared,
          local=sums(w*np.exp(-2*y[:,:,5])),sampled=sums(z[:,:,0]/z[:,:,2]),
          bragg=y[:,:,7].mean(1),weights=w,motion=_motion(x,'failed'),propagation=info,
          symmetry=checks(s,x[1:2,-1])))
if __name__=='__main__':
    run()
