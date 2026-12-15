# SPDX-License-Identifier: Apache-2.0
from evolve import *
def train(pool,name,spec):
    zs=list(batches(pool,trainids,spec))
    reg=.001
    a=fit(zs,reg)
    cv=[fit(zs[:j]+zs[j+1:],reg) for j in range(4)]
    t=[]
    for j,(s,z) in enumerate(zip(trainids,zs)):
        y=tuned(s)
        row=objective(cv[j],z,False).reshape(y.shape)
        p=softmax(row[:,:,0])
        t.append([*pair(row,y),1/(9600*(p*p).sum())])
        np.savez_compressed(out/f'fit_{name}_{s}.npz',**dict(zip('lFehQ',z)))
    info=dict(spec=spec,a=a.tolist(),cv=np.array(cv).tolist(),test=t)
    (out/f'{name}.json').write_text(json.dumps(info,indent=2))
    print(name,a,np.round(t,3),np.mean(t,0),flush=True)
def tests():
    yield 'path',plan([2.],[12],8,True)
    yield 'deep',plan([2.5],[18],12,True)
    yield 'split',plan([1.,2.],[0,12],8,True)
    yield 'soft',plan([1.5],[6],4,True)
    for n in [2,3,6,12]:yield 'd'+str(n),plan([1.],[3],n,False)
if __name__=='__main__':
    with ProcessPoolExecutor(7) as pool:
        for key,spec in tests():train(pool,key,spec)
