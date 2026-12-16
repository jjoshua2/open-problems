# SPDX-License-Identifier: Apache-2.0
"""Preserve the flagged first sample and independently repeat the full protocol."""
import extend as ext
from extend import *
k=cells[-1]

def summary(z):
    prev=ext.raw_data
    try:
        ext.raw_data=lambda key,folder:raw_data(key,'follow')
        return ext.summary(k,z)
    finally:
        ext.raw_data=prev

def draw_again():
    from sample import draw,N,RS,state,from_patunz
    assert state==model(k)
    par=from_patunz(np.load(state))
    assert par[2][-1]==0.
    seed=1630900
    x=np.random.default_rng(seed+77).random((24,N,2))
    x[1::2]=.5+.14*(x[1::2]-.5)
    raw,rates=draw(seed,x,*par,80)
    assert np.isfinite(raw).all()
    Path('follow').mkdir(exist_ok=True)
    np.savez_compressed('follow/'+k+'.npz',rows=raw,rates=rates,seed=seed,
                        sha=hashlib.sha256(state.read_bytes()).hexdigest())
    print(k,seed,rates.mean(0),time.process_time(),flush=True)

def run():
    import pressure
    pressure.params=lambda key:dict(np.load(model(key)))
    pressure.raw_data=lambda key:raw_data(key,'follow')
    pressure.new=[]
    raw=raw_data(k,'follow')['rows']
    f=raw.reshape(-1,raw.shape[-1])
    z=np.vstack([fw.batch(k,f[i:i+32]) for i in range(0,len(f),32)])
    z=z.reshape(*raw.shape[:2],8,2).transpose(2,0,1,3)
    np.savez_compressed('follow/'+k+'_arms.npz',z=z)
    save('follow.json',summary(z))
    save('follow_pressure.json',{k:pressure.test_pressure(k)})

if __name__=='__main__':
    if sys.argv[1]=='report':run()
    else:draw_again()
