# SPDX-License-Identifier: Apache-2.0
"""Continue the two earlier SR experiments with disjoint extension streams."""
from first_edge import raw,balanced
from first_train import (setup,draw,advance,batch,vector,assign,initial,update,
                         points,pressure,np,Path,sys,time)
folder=Path('/workspace/o20_init_lock/retrain/length')
arms=['plasma','shift','edge','prior']
def start(tag,init):
    if tag=='shift':return balanced(tag,init)
    p=setup(tag,init)
    if tag=='edge':
        t,u,c=raw(26,50,13,p[0],p[1],p[-1],8)
        b=t-u-c
        p[2][:8]=b[:-1]-b[-1]
    return p
def train(tag,j):
    init=881+j
    seed=1794000+3000*j
    base=2200000+50000*j
    p=start(tag,init)
    ref=points()[::6]
    assert pressure(p,ref)<0
    t=time.monotonic()
    data,rates=draw(p,seed,1.,24,1,4800,64)
    x=data[:,0,:52].reshape(24,26,2).copy()
    h=rates[:,2].copy()
    path=[vector(p)]
    history=[]
    for step in range(120):
        stream=(seed if step<24 else base)+100*(step+1)
        y,rates=advance(p,x,h,stream,64,32,16)
        x=y[:,-1].copy()
        assert rates[:,0].min()>0
        e,o,g=batch(y.reshape(-1,26,2),p)
        assert np.isfinite(e).all() and np.isfinite(o).all()
        scale=1 if step<80 else (.5 if step<104 else .25)
        assign(p,path[-1]+scale*update(e,o,step))
        score=pressure(p,ref)
        assert score<0,score
        history.append(np.r_[1e6*e.mean(),1e6*e.std(),score,rates.ravel()])
        path.append(vector(p))
        if step%8==7:print(tag,j,step+1,round(time.monotonic()-t,2),flush=True)
    np.savez_compressed(folder/f'{tag}{j}.npz',path=path,history=history,
                        init=init,seed=seed,base=base)
if __name__=='__main__':
    for tag in (sys.argv[2:] or arms):train(tag,int(sys.argv[1]))
