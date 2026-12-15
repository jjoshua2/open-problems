# SPDX-License-Identifier: Apache-2.0
from eval_evolve import *
def cfg(name):return json.loads((out/f'{name}.json').read_text())
def restrict(name):
    zs=[]
    for s in trainids:
        d=np.load(out/f'fit_{name}_{s}.npz')
        l,F,e,h,Q=[d[k] for k in 'lFehQ']
        zs.append((l,F[:,:1],e,h[:,:1],Q[:,:1,:1]))
    return [float(fit(zs,.001)[0]),0.]
def calc(pool,seeds,name):
    info=cfg(name)
    choices={name:info['a']}
    if name in ['path','deep','soft']:
        choices[name+'Initial']=restrict(name)
        choices[name+'Round']={'path':[-7,8],'deep':[-8,9],'soft':[-5.5,6.25]}[name]
    for s,z in zip(seeds,batches(pool,seeds,info['spec'])):
        if s in direct:
            extra=np.load(out/f'{s}.npz')['extra']
            y=np.load(out/f'prior{s}.npz')['tuned']
        else:extra=0;y=tuned(s)
        d={}
        for key,a in choices.items():
            r=objective(np.asarray(a),z,False).reshape(24,400,2)
            r[:,:,0]-=extra
            d[key]=r
        print(name,s,[[*np.round(pair(r,y),3),round(float(stats(r)[3]),3)] for r in d.values()],flush=True)
        np.savez_compressed(out/f'{name}_{s}.npz',**d)

if __name__=='__main__':
    with ProcessPoolExecutor(5) as pool:
        seeds=list(map(int,sys.argv[1].split(','))) if sys.argv[1]!='prior' else direct[:2]+new
        for name in sys.argv[2:]:
            if name=='baseline':baseline(pool,seeds)
            else:calc(pool,seeds,name)
