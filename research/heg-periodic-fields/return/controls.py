"""Equal-dimensional donor controls and larger-cell tests."""
from confirm import *

def transfer(g,n,r):
    a=source(n,r)[:-1].reshape(5,11)[:4][:,[0,1,5,6,7]].copy()
    if g.n==g.u:
        a[:,0]=(a[:,0]+a[:,1])/2
        a[:,2]=(a[:,2]+a[:,3]+2*a[:,4])/4
    return a.ravel()

def candidates(g,y):
    small=isinstance(g,Gas)
    dim=21 if small else 20
    V3=transfer(g,14,30)
    V2=transfer(g,26 if g.n!=26 else 42,20)
    V1=np.zeros(20)
    V1[7:10]=1  # one spin-blind width at 0.68
    f=[];Q=[]
    for a in chunks(y,128):
        z=arrays(g,a[:,7:]) if small else modes(g,a[:,7:],2,1)
        f.append(z[:,:,0].copy())
        Q.append((z[:,:,1:]@z[:,:,1:].transpose(0,2,1))*(5e5/g.n/g.r**2))
    d=(np.vstack(f),np.vstack(Q),y[:,:,5].flatten())
    pairs=[i for i in range(20) if i%5<2 and (i%5==0 or g.n!=g.u)]
    if small:pairs.append(20)
    basis=np.eye(dim)[:,pairs]
    out={'pairs':fit(d,basis=basis)[0]}
    for name,v in [('pairs3d',V3),('pairs2d',V2),('onewidth',V1)]:
        out[name]=fit(d,basis=np.column_stack([basis,np.r_[v,0.] if small else v]))[0]
    b=np.column_stack([basis,np.r_[V3,0.] if small else V3,np.r_[V2,0.] if small else V2])
    out['both']=fit(d,basis=b)[0]
    if small:
        for k in ['pairs','pairs3d']:
            np.testing.assert_allclose(out[k],frozen[f'{g.n}_{g.r}'][k],rtol=2e-4,atol=1e-4)
        out['all']=np.array(frozen[f'{g.n}_{g.r}']['all'])
    else:
        p=json.load(open(root/f'screen/{g.n}_{g.r}.json'))['2']['models']
        out['vec']=np.array(p['vec'])[:-1].reshape(4,8)[:,:5].ravel().tolist()+[p['vec'][-1]]
        out['all']=p['all']
    return {k:np.asarray(v).tolist() for k,v in out.items()}

def fit_all(item):
    g,y=dataset(item)
    m=candidates(g,y[:,:192] if isinstance(g,Gas) else y[:12])
    json.dump(m,open(root/f'controls/{item}.json','w'),indent=1)
    print('frozen',item,flush=True)

def evaluate(item):
    g,y=dataset(item)
    m=json.load(open(root/f'controls/{item}.json'))
    if isinstance(g,Gas):
        a=np.load(f'../banks/{item}_fresh.npy')[:,::4]
        t=measure(g,a,m)
        D=np.concatenate([np.zeros_like(t[:,:,:1]),t],2)
        names=['base','grok']+list(m)
    else:
        a=np.load(f'../banks/bigcheck{item}.npy')
        for key,src in [('size','37_10' if g.u==g.n else '74_10')]:
            if g.r!=10 or src==item:continue
            spec=np.array(json.load(open(root/f'screen/{src}.json'))['2']['models']['all'])
            # At fixed density change size with a 256-configuration recenter only.
            spec[-1]=-modes(g,y[:8,:32,7:],2)[:,:,0].mean(0)@spec[:-1]
            m[key]=spec.tolist()
        C=[]
        for v in m.values():
            if len(v)==21:
                z=np.zeros((4,8));z[:,:5]=np.array(v[:-1]).reshape(4,5)
                v=np.r_[z.ravel(),v[-1]]
            C.append(v)
        t=arms(g,a,2,np.array(C).T,1.5)
        D=np.concatenate([np.zeros_like(t[:,:,:1]),t],2)
        names=['base']+list(m)
    out=stats(g,a,D,names)
    out['evaluation_rows']=len(a)*a.shape[1]
    if 'size' in m:out['size']=m['size']
    print(item,'3D vs ctrl',[(k,round(v['gain'],2),round(v['se'],2)) for k,v in out['by_trial']['pairs3d'].items()],'best',np.round(out['all_energy'],1),flush=True)
    json.dump(out,open(root/f'checks/ctrl_{item}.json','w'),indent=1)
if __name__=='__main__':
    for item in sys.argv[2:]:
        (fit_all if sys.argv[1]=='fit' else evaluate)(item)
