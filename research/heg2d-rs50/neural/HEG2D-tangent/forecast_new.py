# SPDX-License-Identifier: Apache-2.0
"""Four-corner and reciprocal predictions from old 15 draws or evaluation on direct draws."""
from base import *
from transfer import new,anchor,shift
from arms import cusps
from coupling import contrasts

def batch(k,raw,source=False):
    n,r,up,L=box(k)
    x,u=positions(raw,n)
    t=r/15 if source else 1.
    a,b=shift(x,k) if source else (np.zeros(len(x)),np.zeros_like(u))
    F,G=features(x,L,r)
    coef=np.column_stack([spectral,reciprocal(r)])
    f,g=F[:,ids]@coef,G[:,:,ids]@coef
    s=1e6/(2*n*L**2)
    q,Q=gauss(x,L,up,r/4)
    base=(raw[:,0]-raw[:,1]*1e6)/t**2+1e6*raw[:,1]/t
    out=[np.column_stack([2*a,base+s*dot(b,b)])]
    R=np.concatenate([(u+b)[:,:,None],g,Q[:,:,None]],axis=2)
    v=u.copy()
    y=x.copy()
    div=a*0
    ld=a*0
    for j in range(1,9):
        D,H,T=fields(y,v,n/26)[2:5]
        J=np.eye(2*n)+H/8
        sign,dl=np.linalg.slogdet(J)
        assert (sign==1).all()
        ld+=dl
        inv=np.linalg.inv(J)
        div-=np.einsum('nij,nij->n',inv,T)/8
        R=inv@R
        v=mul(J,v)
        y+=D.reshape(x.shape)/8
        if j not in [4,8]:continue
        intercept=base+1e6*(energy(y,L)-energy(x,L))+s*(div-dot(u,u)-2*dot(u,b))
        Y,dY=gauss(y,L,up,r/4)
        for family,amp,fix in [(0,.5,False),(0,1.,False)]+([(1,1.,False),(0,1.,True),(1,1.,True)] if j==8 else []):
            grad=R[:,:,0]+amp*R[:,:,family+1]
            e=intercept-2*s*amp*dot(u,g[:,:,family])
            l=ld+2*a+2*amp*f[:,family]
            if fix:
                grad+=dY-R[:,:,3]
                e-=2*s*(dot(v,dY)-dot(u,Q))
                l+=2*(Y-q)
            out.append(np.column_stack([l,e+s*dot(grad,grad)]))
    return np.stack(out,axis=1)[:,[0,1,3,2,4,5,6,7]]


def report(z):
    a=[stats(v) for v in z]
    d=contrasts(a[1:5])
    d['arms']={}
    for j,name in enumerate(['base','short','map_only','amp_only','full','rec','full_fix','rec_fix']):
        m=a[j]
        d['arms'][name]=dict(energy=m[0],se=max(blocks(m[1]),(len(m[2])-1)*se(m[2])),ess=m[3],
                            peak=m[5],vs_base=gain(m,a[0]))
    for ref,y,name in [(4,6,'spectral'),(5,7,'reciprocal')]:
        d[name]=change(z[y],z[ref],True)
    return d


def generate(k,source):
    a=raw_data(anchor(k) if source else k)['rows']
    f=a.reshape(-1,a.shape[-1])
    z=np.vstack([batch(k,f[i:i+32],source) for i in range(0,len(f),32)]).reshape(*a.shape[:2],8,2)
    z=z.transpose(2,0,1,3)
    np.savez_compressed(('forecasts/' if source else 'observations/')+k+'.npz',z=z)
    d=report(z)
    print(k,'source',source,np.round([d[j] for j in ['map','amplitude','interaction','both']],2),
          'corrections',d['spectral']['gain'],d['reciprocal']['gain'],
          'minESS',min(v['ess'] for v in d['arms'].values()),'peak',max(v['peak'] for v in d['arms'].values()),flush=True)
    return d

if __name__=='__main__':
    import sys
    source='--direct' not in sys.argv
    start=time.process_time()
    result={}
    folder='forecasts' if source else 'observations'
    Path(folder).mkdir(exist_ok=True)
    for k in new:
        result[k]=generate(k,source)
        save(folder+'.json',result)
    print('CPU',time.process_time()-start)
