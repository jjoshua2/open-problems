# SPDX-License-Identifier: Apache-2.0
from forecast import old,src,dims,keys,targets,np,json,Path
from equations import unpack,evaluate,stats,weights
from report import gain,rhat,se,blocks
from response import spectral,reciprocal,solve,matrix
from coupling import contrasts
from geometry import ids,row

def save(file,d):
    Path(file).write_text(json.dumps(d,indent=1,allow_nan=False,
        default=lambda x:x.tolist())+'\n')


def select(R,sl=slice(None),idx=range(4)):
    l,e,f,m,K=R
    ix=list(idx)
    return l[sl],e[sl],f[sl][:,:,ix],m[sl][:,:,ix],K[sl][:,:,ix,:][:,:,:,ix]


def archive(k):
    if dims(k)[1]==5:
        a=np.load(src/'archive'/(k+'.npz'))
        b=np.load(src/'archive'/(k+'_half.npz'))
        z=a['z']
        K=np.empty((*z.shape[:2],4,4))
        i,j=np.triu_indices(4)
        K[:,:,i,j]=K[:,:,j,i]=z[:,:,10:]
        return np.stack([0*a['e'],a['e']],-1),[select(unpack(b['z']),idx=ids),
                                   (z[:,:,0],z[:,:,1],z[:,:,2:6],z[:,:,6:10],K)]
    for path in ['../HEG2D-repair','../HEG2D-hierarchy']:
        f=Path(path,'archive',k+'.npz')
        if f.exists():
            a=np.load(f)
            return a['base'],[select(unpack(a['z'][:,:,i]),idx=ids) for i in [0,1]]
    raise ValueError(k)


def fresh(k,folder='draws',steps=8):
    z=np.load(Path(folder,k+'_'+str(steps)+'.npz'))['z']
    base=z[:,:,0,1]
    return np.stack([base*0,base],-1),[select(row(z[:,:,i])) for i in range(4)],z


def corners(rows,sl=slice(None),a=spectral):
    return [evaluate(select(rows[i],sl,range(len(a))),b*a)
            for i,b in [(0,.5),(1,.5),(0,1.),(1,1.)]]


def archived(k):
    base,rows=archive(k)
    def unscale(R,d):
        l,e,f,m,K=R
        return l,e,f/d,m/d,K/d**2
    out=[unscale(R,d) for R,d in zip(rows,[.5,1.])]
    for j,sl in enumerate([slice(16),slice(16,None)]):
        c=contrasts(list(map(stats,corners(out,sl))))
        for name in keys:
            np.testing.assert_allclose(c[name],old[j][k][name],atol=1e-7)
    return base,out


def details(ys):
    arms=list(map(stats,ys))
    c=contrasts(arms)
    signs=np.array([[1,-1,0,0],[1,0,-1,0],[-1,1,1,-1],[1,0,0,-1]])
    loo=signs@np.array([a[2] for a in arms])
    influence=np.einsum('ij,jkl->ikl',signs,[a[1] for a in arms])
    c.update(loo_range=np.stack([loo.min(1),loo.max(1)],1),
             jack_cov=np.cov(loo)*(loo.shape[1]-1)**2/loo.shape[1],
             rhat=[rhat(y) for y in influence],peak_weight=[a[4] for a in arms])
    return c


def fresh_report(k,folder='draws'):
    base,rows,z=fresh(k,folder)
    c=details(corners(rows[2:]))
    y=np.load(Path(folder,k+'.npz'))
    n=dims(k)[0]
    x=y['rows'][:,:,2:2+2*n].reshape(len(base),-1,n,2)
    mode=(abs(np.exp(2j*np.pi*x).mean(2))**2).mean(2)
    c.update(base_rhat=rhat(base[:,:,1]),mode_rhat=rhat(mode),mode=[a.mean() for a in (mode[::2],mode[1::2])],
             rates=y['rates'].mean(0),min_move=y['rates'][:,0].min(),seed=int(y['seed']))
    splits={}
    for name,sl in [('spread',np.s_[::2]),('compact',np.s_[1::2]),('first',np.s_[:,:40]),
                    ('last',np.s_[:,40:]),('pilot',np.s_[:12]),('validation',np.s_[12:])]:
        m=contrasts(list(map(stats,corners(rows[2:],sl))))
        splits[name]={a:m[a] for a in keys}
        b=base[sl][:,:,1]
        splits[name]['base']=[b.mean(),blocks(b)]
    c['splits']=splits
    c['start_z']={a:(u-v)/np.hypot(du,dv) for a in keys+['base']
                  for (u,du),(v,dv) in [(splits['spread'][a],splits['compact'][a])]}
    c['flag']=bool(max(c['rhat']+[c['base_rhat']])>1.05 or max(map(abs,c['start_z'].values()))>3)
    c['reject_overlap_or_stuck']=bool(min(c['ess'])<.15 or max(c['peak_chain'])>.25 or c['min_move']==0)
    print(k,np.round([c[a] for a in keys],2).tolist(),np.round(c['rhat']+[c['base_rhat']],3),
          np.round([min(c['ess']),max(c['peak_chain'])],2),c['flag'])
    return c


if __name__=='__main__':
    save('new.json',{k:fresh_report(k) for k in targets})
