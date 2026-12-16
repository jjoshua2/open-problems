# SPDX-License-Identifier: Apache-2.0
"""Separate the finite mixed saving into a fixed-measure cross term and weight response."""
from base import *
from audit import diag

def pieces(z):
    # 00, 10, 01, 11. The mixed integrand cancels all reference and linear terms.
    w=np.stack([weights(y[:,:,0]) for y in z])
    e=z[:,:,:,1]
    mean=(w*e).sum((1,2))
    gain=mean[0]-mean[3]
    mix=mean[1]+mean[2]-mean[0]-mean[3]
    metric=(w[0]*(e[1]+e[2]-e[0]-e[3])).sum()
    return np.r_[gain,mix,metric,mix-metric]
def split(label):
    z=np.load('action/'+label+'.npz')['z'][:,:,:4,:].transpose(2,0,1,3)
    np.testing.assert_allclose(z[1,:,:,0]+z[2,:,:,0],z[0,:,:,0]+z[3,:,:,0],atol=1.e-9)
    val=pieces(z)
    jk=np.array([pieces(np.delete(z,i,1)) for i in range(z.shape[1])])
    err=jk.std(axis=0,ddof=1)*23/np.sqrt(24)
    out={j:[a,b] for j,a,b in zip(['gain','mix','kinetic','weights'],val,err,strict=True)}
    tests=diag(z,{1:1,2:1,0:-1,3:-1})
    out['mix']=tests['value']
    out['mixed_diagnostics']=tests
    out['gain']=diag(z,{0:1,3:-1})['value']
    print(label,np.round([out[j] for j in ['gain','mix','kinetic','weights']],3).tolist(),flush=True)
    return out

def summarize(labels):
    d={j:split(j) for j in labels}
    a={}
    for j,g in [('locked30',['18','29','37','42','58']),('balanced',['18','42','58']),
                ('converted',['29','37']),('fresh',['18new','26new'])]:
        if set(g)<=set(d):
            a[j]={}
            for arm in ['time','time_long3']:
                tables=[json.loads(Path('action',name+'.json').read_text())[arm] for name in g]
                if all(t['pass_stats'] for t in tables):
                    b=np.array([t['value'] for t in tables])
                    a[j][arm]=[b[:,0].mean(),np.linalg.norm(b[:,1])/len(g)]
    return dict(arms=d,groups=a)

if __name__=='__main__':
    v=summarize(sorted(x.stem for x in Path('action').glob('*.npz')))
    print(v['groups'])
    save('action_split.json',v)
