# SPDX-License-Identifier: Apache-2.0
"""Log-density derivatives of the mixed response, including starting correlations."""
from base import *
from scipy.special import ive

labels=['radial','charge','contact','rpa4','rpa8','rpa2','ladder','neighbor']
def directions(x,k):
    n,r,up,L=box(k)
    def half(z):return tuple(t*.5 for t in z)
    out=[half(radial_j(x,k)),half(planes(x,k)),half(gauss(x,L,up,r/4))]
    out.extend(rpa(x,k,c) for c in (4,8,2))
    # Coulomb relative solution in partial wave l, normalized after dividing by R^l.
    i,j=np.triu_indices(n,1)
    m=2*((i<up)==(j<up)).astype(int)
    a=np.pi*(x[:,i]-x[:,j])
    R=L/np.pi*np.linalg.norm(np.sin(a),axis=2)
    z=2*np.sqrt(R)
    v=np.sqrt(R)*ive(m+1,z)/ive(m,z)
    # R v' = R - v^2 - m v, from the radial equation.
    d=(R-v*v-m*v)/R
    out.append((v.sum(1),aggregate(n,i,j,(d/R)[:,:,None]*(L**2/(2*np.pi))*np.sin(2*a))))
    if r==15 and k!=spin:
        # Actual local derivative along the fractional 10 to 20 coefficient interpolation.
        def near(t):
            key=k[:-2]+str(t)
            return [a+b for a,b in zip(radial_j(x,key),planes(x,key))]
        out.append(tuple(1.5*(b-a) for a,b in zip(near(10),near(20))))
    return out


def batch(k,raw,test):
    n,r,up,L=box(k)
    s=1e6/(2*n*L**2)
    x,u=positions(raw,n)
    directions0=directions(x,k)
    F=np.column_stack([f for f,g in directions0])
    G=np.stack([g for f,g in directions0],axis=2)
    if test:
        dx=np.random.default_rng(262).normal(size=x.shape)/n
        h=2e-5
        for j,((a,_),(b,_)) in enumerate(zip(directions(x+h*dx,k),directions(x-h*dx,k))):
            np.testing.assert_allclose((a-b)/(2*h),dot(dx.reshape(len(x),-1),G[:,:,j]),atol=2e-5,rtol=1e-5)
    f,g=features(x,L,r)
    a=f[:,ids]@spectral
    q=g[:,:,ids]@spectral
    tau=tau50*(r/50)**1.5
    da=np.zeros(len(x))
    dq=np.zeros_like(q)
    for h in [-.0001,.0001]:
        p,B=potential(x,L,tau*np.exp(-h/2))
        da-=tau*spectral[0]*p[:,2]/(2*h)
        dq-=tau*spectral[0]*B[:,:,2]/(2*h)
    W=np.concatenate([u[:,:,None],q[:,:,None],dq[:,:,None],G],2)
    R=W.copy()
    y=x.copy()
    v=u.copy()
    ld=np.zeros(len(x))
    div=ld.copy()
    out=[]
    for step in range(1,9):
        D,H,T=fields(y,v,n/26)[2:5]
        J=np.eye(2*n)+H/8
        sg,z=np.linalg.slogdet(J)
        assert np.all(sg==1)
        inv=np.linalg.inv(J)
        R=inv@R
        ld+=z
        div-=s*np.einsum('nij,nij->n',inv,T)/8
        v=mul(J,v)
        y+=D.reshape(y.shape)/8
        if step not in [4,8]:continue
        V=raw[:,1]*1e6+1e6*(energy(y,L)-energy(x,L))
        kinetic=raw[:,0]-raw[:,1]*1e6+s*(dot(R[:,:,0],R[:,:,0])-dot(u,u))+div
        m=2*s*(np.einsum('ni,nij->nj',R[:,:,0],R[:,:,1:])-np.einsum('ni,nij->nj',u,W[:,:,1:]))
        cross=s*np.einsum('ni,nij->nj',R[:,:,1],R[:,:,1:])
        for b in [.5,1.]:
            e=kinetic+V+b*m[:,0]+b*b*cross[:,0]
            # Columns are log weights, energy, paired log and integrand derivatives.
            logs=np.column_stack([b*a,2*b*da,2*F])
            de=np.column_stack([-2*kinetic-V-1.5*b*m[:,0]-b*b*cross[:,0],
                                b*m[:,1]+2*b*b*cross[:,1],m[:,2:]+2*b*cross[:,2:]])
            out.append(np.column_stack([ld+2*b*a,e,logs,de]))
    return np.stack(out,axis=1)[:,[0,2,1,3]]


def estimate(z):
    parts=[]
    for j,sign in enumerate([-1,1,1,-1]):
        a=z[:,:,j]
        w=weights(a[:,:,0])
        e=a[:,:,1]
        m=(w*e).sum()
        dlog,de=np.split(a[:,:,2:],2,axis=-1)
        der=np.einsum('ij,ijk->k',w,de+(e-m)[:,:,None]*dlog)
        parts.append(sign*np.r_[m,der])
    I,*d=sum(parts)
    v=-np.array(d)/I
    fixed=v[0]+v[1]
    J=v[2]+v[3]
    return np.r_[I,v,fixed,fixed+J,fixed+J+v[4],fixed+v[5],fixed+v[6],fixed+v[7],fixed+v[8]]


def report(k,z):
    s=estimate(z)
    jk=np.array([estimate(np.delete(z,i,0)) for i in range(len(z))])
    er=jk.std(axis=0,ddof=1)*(len(z)-1)/np.sqrt(len(z))
    names=['I','units','width']+labels[:len(s)-10]+['frozen','sqrt','cusp','RPA4','RPA8','RPA2','ladder_total']
    assert len(s)==len(names)
    d={name:[p,e] for name,p,e in zip(names,s,er)}
    if 'neighbor' in names:
        i=names.index('neighbor')
        p=jk[:,i]+jk[:,names.index('frozen')]
        d['observed_J']=[s[i]+d['frozen'][0],(len(z)-1)*se(p)]
    print(k,{name:round(t[0],4) for name,t in d.items()},flush=True)
    return d


def task(k):
    start=time.process_time()
    raw=raw_data(k)['rows']
    x=raw.reshape(-1,raw.shape[-1])
    z=np.vstack([batch(k,x[i:i+32],i==0) for i in range(0,len(x),32)]).reshape(*raw.shape[:2],4,-1)
    if k in development:
        ref=np.load(old/'draws'/(k+'_arms.npz'))['y'][:4]
        np.testing.assert_allclose(z[:,:,:,:2],ref.transpose(1,2,0,3),atol=1e-7,rtol=0.)
    np.savez_compressed('cache/'+k+'_slope.npz',z=z)
    print('CPU',time.process_time()-start,flush=True)
    return report(k,z)


if __name__=='__main__':
    result={}
    for k in development:
        result[k]=task(k)
        save('slope.json',result)
