"""Frozen density rule vs a separately optimized scalar and pair relaxation."""
from compress import *
from measure import info,calc
def coord(tag):
    y,d,n,tri,r=info(tag)
    cols=np.r_[0:10,20:23]
    if (cache/('triple'+tag+'.npz')).exists():
        a=load(tag)
        return [a[0],a[1][:,:,cols],a[2][:,:,cols][:,:,:,cols],a[3][:,:,cols]]
    assert tag.startswith(('bf','follow','bare','crystal','freshfixed','repbf'))
    x=y[:,:,7:].reshape(-1,n*d);K=5e5/n/r**2;F=[];Q=[]
    for i in range(0,len(x),192):
        z=calc(x[i:i+192],d,n,tri)[:,cols];g=z[:,:,1:]
        F.append(z[:,:,0].copy());Q.append(K*(g@g.transpose(0,2,1)))
    e=y[:,:,5]
    f=np.vstack(F).reshape(*e.shape,13);q=np.vstack(Q).reshape(*e.shape,13,13)
    return e,f,q,np.zeros_like(f)
def forecast(tag):
    _,d,n,tri,r=info(tag);a=coord(tag)
    e,f,q,cross=split(a);G=q.mean((0,1),dtype=float);c=f.mean((0,1))
    cry=tag.startswith('crystal')
    root=2/3 if cry else 2/(1+d)
    strength=r/((2 if cry else 1)*(1+d))
    pair=np.eye(13)[:,:10]
    D=np.r_[np.zeros(10),direction(root)[20:23]]
    def model(t):
        z=np.r_[t[:10],t[10:],np.zeros(7),-t@c,1.,1.]
        return dict(step=z.tolist(),**evaluate(split(a,False),t,c))
    proj=D.copy();proj[:10]=-fit(G[:10,:10],G[:10]@D,.006)
    # Freeze the zero-energy rule before accessing train energies.
    prediction=proj*strength
    b=(e.ravel()-e.mean())@f.reshape(-1,13)/e.size+cross.mean((0,1))
    p=pair@fit(G[:10,:10],-b[:10],.006)
    B=np.c_[pair,D];Q=B.T@G@B
    u=-fit(Q,B.T@b,.006);t=B@u
    T=-(b@proj)/(proj@G@proj)
    ans=dict(root=root,strength=strength,optimum=u[-1],projectedRoot=T,pure=model(prediction),pair=model(p),
             step=model(p+prediction),tuned=model(t),raw=model(strength*D))
    print(tag,'lambda',np.round([strength,u[-1]],2),'gains',*[round(ans[k]['gain'][0],2) for k in ('pure','pair','step','tuned','raw')],'ess',round(ans['pure']['ess'],2),flush=True)
    dump('predict'+tag,ans)
if __name__=='__main__':
    for tag in sys.argv[1:]:forecast(tag)
