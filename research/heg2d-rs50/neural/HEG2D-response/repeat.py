# SPDX-License-Identifier: Apache-2.0
"""Independent repeat of the frozen comparison. Keep the original locked script intact."""
from pathlib import Path
import hashlib,sys
from report import np,save,stats,gain,rhat,blocks
from bridge import measure,spectral,long

def repeat():
    src=Path('bridge.py').read_text()
    digest=hashlib.sha256(src.encode()).hexdigest()
    assert digest+'  bridge.py' in Path('bridge.sha256').read_text()
    for before,after in [('8174023','9987415'),('3391000','4081000'),('24,180,240','24,240,240'),
                         ('archive/bridge.npz','archive/repeat.npz'),('bridge.json','repeat.json')]:
        assert src.count(before)==1 if before not in ('archive/bridge.npz',) else src.count(before)==2
        src=src.replace(before,after)
    ns={'__name__':'repeat_impl'}
    exec(compile(src,'repeat_impl','exec'),ns)
    if '--generate' in sys.argv:ns['draw']()
    return ns['analyze']()

def pool():
    data=[np.load('archive/'+s+'.npz') for s in ['bridge','repeat']]
    z=np.concatenate([v['z'] for v in data])
    logs=np.concatenate([v['logs'] for v in data])
    def trial(i,a):
        y=measure(z[:,:,i],a)
        y[:,:,0]-=logs
        return stats(y)
    a,b,c=trial(0,spectral),trial(1,long),trial(1,spectral)
    out=dict(primary=gain(b,a),coefficients=gain(b,c),length=gain(c,a),
             rhat=rhat(a[1]-b[1]),loo=[(a[2]-b[2]).min(),(a[2]-b[2]).max()])
    for k,m in [('short',a),('long',b),('doubled',c)]:
        out[k]=dict(energy=m[0],se=max(blocks(m[1]),47*m[2].std(ddof=1)/np.sqrt(48)),
                    ess=m[3],chain=m[5],rhat=rhat(m[1]))
    return out
if __name__=='__main__':
    save('repeat.json',repeat())
    d=pool()
    print('pooled',d,flush=True)
    save('pooled.json',d)
