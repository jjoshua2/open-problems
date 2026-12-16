# SPDX-License-Identifier: Apache-2.0
"""Prospective 29-electron density tests using the longer schedule."""
from holdout import long_run
from portable import generate
from size_eval import measure,run
from size_checks import checks
from draw_size import sample
from base import *
import sys
keys=['29_P_29_0_20','29_P_29_0_40']
def model(k):return Path('future',k+'_model.npz')
def setup():
    Path('future').mkdir(exist_ok=True)
    for k in keys:
        inst,p=generate(29,box(k)[1],True)
        np.savez(model(k),**p)
        save('instances/'+k+'.json',inst)

def assess(prediction):
    out={}
    for k in keys:
        z=np.load(Path('future',k+'_arms.npz'))['z']
        d=measure(k,z,'future',model(k))
        d.pop('forecast_z')
        data=np.array([d[j][:2] for j in ['map','amplitude','interaction','both']])
        for m in ('response','fixed'):
            p=np.array(prediction[m+k[-2:]])
            diff=data[:,0]-p[:,0]
            se=np.hypot(data[:,1],p[:,1])
            d[m]=dict(residual=diff,se=se,z=diff/se)
        print(k,data,d['response'],d['fixed'],d['arms']['rec_fix']['vs_base'])
        out[k]=d
    for m in ('response','fixed'):
        out[m+'_mae']=np.mean([np.abs(out[k][m]['residual'][:2]) for k in keys])
    return out

if __name__=='__main__':
    arg=sys.argv[1]
    if arg=='setup':setup()
    elif arg=='report':
        for k in keys:run(k,'future',model(k))
        save('future.json',assess(json.loads(Path('density_path.json').read_text())['long29']))
    elif arg=='check':
        save('future_checks.json',{k:checks(k,model(k),'future',dict(primary=np.load(model(k))['p'])) for k in keys})
    else:
        # long_run imports the 37/40 sampler. Use its schedule edits at the correct target.
        import holdout
        holdout.rare40=arg
        long_run()
        sample(arg,1766100+keys.index(arg)*100,'future',model(arg))
