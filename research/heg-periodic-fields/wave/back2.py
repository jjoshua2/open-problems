"""Does cancellation of the existing bounded amplitude pay on square cells?"""
from energy import *
from study import indices,fit,chunks
from predict import constrained
from confirm import stats
def test(item):
    g,c,o,s=init(item)
    y=np.load(cache/f'wave{item}.npy')
    local=np.load(cache/f'truth{item}.npz')['local']
    F=[];Q=[]
    # Append the actual old limited field as one more basis function.
    for a in chunks(y,128):
        z=features2(g,a[:,7:])
        u=(z.transpose(0,2,1)@c[:-1])
        t=u[:,0]+c[-1];f=1+(t/1.5)**6
        u[:,0]=t*f**(-1/6);u[:,1:]*=f[:,None]**(-7/6)
        h=np.concatenate([z,u[:,None]],1)
        F.append(h[:,:,0].copy())
        Q.append((h[:,:,1:]@h[:,:,1:].transpose(0,2,1))*(5e5/g.n/g.r**2))
    f=np.vstack(F);q=np.vstack(Q)
    m=len(y)//2;h=m*y.shape[1]
    d=f[:h],q[:h],local[:m].flatten()
    ids=indices(g,list(range(8)))+list(range(32,40))
    models={'refit':fit(d,idx=ids)[0],
            'free':fit(d,idx=ids+[40])[0],
            'tie':constrained(d,-np.eye(41)[40],ids)}
    C=np.column_stack(list(models.values()))
    t=f[h:]@C[:-1]+C[-1]
    b=1+(t/1.5)**6
    val=np.stack([t*b**(-1/6),((q[h:]@C[:-1])*C[:-1]).sum(1)*b**(-7/3)],2)
    D=val.reshape(m,y.shape[1],-1,2)
    yy=y[m:].copy();yy[:,:,5]=local[m:]
    a=stats(g,yy,np.concatenate([np.zeros_like(D[:,:,:1]),D],2),['current']+list(models))
    a['coeff']={k:v.tolist() for k,v in models.items()}
    print(item,models['free'][-2],[(k,v['current']['gain'],v['current']['se']) for k,v in a['by_trial'].items()],np.round(a['weights_ess'],2),flush=True)
    save('back2_'+item,a)
if __name__=='__main__':
    for item in sys.argv[1:]:test(item)
