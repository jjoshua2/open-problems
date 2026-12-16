# SPDX-License-Identifier: Apache-2.0
"""Remove the exact uniform one-bond mean before forming local moments."""
from cell_cross import *
from base import weights
width=np.array([.8,1.3,2.])
def uniform(tri,m,res):
    A,R,star,beta=geometry(tri)[:4]
    z=np.indices((res,res)).reshape(2,-1).T@A/res
    ph=2*np.pi*z@star.T
    base=beta*26/(2*np.pi)*(1-np.cos(ph)).sum(1)
    g=beta*np.sin(ph)@star*np.sqrt(26*np.pi)/(2*np.pi)
    w=np.exp(-base[:,None]/width**2)
    t=(g[:,0]+1j*g[:,1])[:,None]/width
    return (26-1)*(w*t**m).mean(0)
def constants():
    values={}
    for tri in [False,True]:
        for m in (2,4,6):
            z=uniform(tri,m,128)
            np.testing.assert_allclose(z,uniform(tri,m,64),atol=1.e-11,rtol=0)
            assert abs(z.imag).max()<1.e-12
            if m%(6 if tri else 4):assert abs(z).max()<1.e-12
            values[str(int(tri))+'_'+str(m)]=z.real
    return values
@lru_cache(None)
def moment(tri):
    star,beta=geometry(tri)[2:4]
    offset=uniform(tri,4,128).real
    def fn(x):
        z=x.reshape(26,2)
        ph=2*j.pi*(z[ii]-z[jj])@star.T
        base=beta*26/(2*j.pi)*(1-j.cos(ph)).sum(1)
        g=beta*j.sin(ph)@star*j.sqrt(26*j.pi)/(2*j.pi)
        v=j.exp(-base[:,None]/width**2)*((g[:,0]+1j*g[:,1])[:,None]/width)**4
        y=j.zeros((26,3),dtype=j.complex128).at[ii].add(v).at[jj].add(v)-offset
        b=y.real**2+y.imag**2
        return (4*b/(4+b)).sum(0)
    def jets(x):
        f,p=jax.vjp(fn,x.ravel())
        return f,jax.vmap(p)(j.eye(3))[0].T
    return jax.jit(jax.vmap(jets))
def make_center(name):
    tri,r,a,*_=source(name)
    x,u=positions(a.reshape(-1,106),26)
    s=1.e6/(52*26*np.pi*r**2)
    data=json.loads((root/'scan.json').read_text())['tri']
    states={}
    for m,key in [(16,'old'),(24,'fit')]:
        b=vector(r,m,key)
        v=np.array(data[str(m)+key]['four']['v'])[34:37]*np.sqrt(r/42)
        states[m]=(b,v,bank(name,m))
    def batch(i):
        y=x[i:i+32].copy()
        base=u[i:i+32]
        _,B=features(y,tri,r)
        F,G=map(np.asarray,moment(tri)(y))
        D=np.stack([base+B@states[m][0] for m in (16,24)],2)
        R=np.concatenate([D,G],2)
        result={}
        for step in range(1,25):
            g,H,_=tensor(tri)(y,base)
            R=np.linalg.solve(np.eye(52)+H/8,R)
            y+=g.reshape(y.shape)/8
            if step in states:
                b,v,t=states[step]
                h=R[:,:,2:]@v
                ell=2*s*(dot(R[:,:,0 if step==16 else 1],h)-dot(base,G@v))
                result[step]=np.column_stack([2*F@v,ell,s*dot(h,h)])
        return result
    chunks=[batch(i) for i in range(0,len(x),32)]
    result={}
    for m,l,f,scales in pressure_data(name):
        if m not in states:continue
        b,v,t=states[m]
        tag=str(m)
        old=cost(*t,b)
        vb=np.zeros_like(b)
        vb[34:37]=v
        raw=cost(*t,b+vb)
        z=np.vstack([c[m] for c in chunks])
        centered=old+np.column_stack([z[:,0],z[:,1]+z[:,2]]).reshape(old.shape)
        raw_cost=np.einsum('i,nij,j->n',vb,t[3],vb)
        if tri:np.testing.assert_allclose(raw,centered,atol=1e-7,rtol=0)
        A=geometry(tri)[0]
        cen=A.sum(0)/2
        pts=(cen+scales[:,None,None,None]*(positions(a[:8,0],26)[0]-cen)).reshape(-1,26,2)
        amp=np.asarray(moment(tri)(pts)[0])@v
        checks=[press(l,f,scales,b),press(l,f,scales,b+vb),press(l+2*amp,f,scales,b)]
        result.update({tag+'_base':old,tag+'_raw':raw,tag+'_center':centered,
                       tag+'_cost':np.stack([raw_cost,z[:,2]],axis=1),tag+'_pressure':checks})
    np.savez_compressed(root/(name+'_center.npz'),**result)
def center_score(name):
    z=np.load(root/(name+'_center.npz'))
    out={}
    for m in ('16','24'):
        a,b,c=[z[m+'_'+k] for k in ['base','raw','center']]
        p=z[m+'_pressure']
        ok=safety(name)['ok'] and max(p)<0
        gain=lambda x,y:compare([x,y],{0:1,1:-1},ok)
        K=weights(a[:,:,0].ravel())@z[m+'_cost']
        row=dict(pressure=p,kinetic=K,base=describe(a),raw=describe(b),center=describe(c),
                 vs_base=gain(a,c),vs_raw=gain(b,c),raw_gain=gain(a,b))
        out[m]=row
        print(name,m,'cost',K.round(3),'vs_base',np.round(row['vs_base']['value'],3),row['vs_base']['admit'],
              'vs_raw',np.round(row['vs_raw']['value'],3),row['vs_raw']['admit'],flush=True)
    return out
if __name__=='__main__':
    save(root/'uniform.json',constants())
    for name in sys.argv[1:]:
        make_center(name)
        save(root/(name+'_center.json'),center_score(name))
