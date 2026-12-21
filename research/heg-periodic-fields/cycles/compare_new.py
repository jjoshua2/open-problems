from iterate import *
import grok
from scipy.sparse import csr_matrix
from hashlib import sha256
ext=ct.CDLL('./cycles/ext.so')
ext.nodes.argtypes=libn.nodes.argtypes;ext.nodes.restype=None
def geom(g,css,b):
    q=np.array([a for a in grok.product(range(-3,4),repeat=3) if a>(0,)*3])
    m=(q*q).sum(1)
    G,_,i,j,l,o,c=(grok._css6_geometry if css else grok._bisp8_geometry)(q,m)
    G=G*2*np.pi/g.L
    S=np.ones((g.n,1));S[g.u:]=-1
    mats=[csr_matrix((b[o]/c[o],(idx,np.arange(len(i)))),shape=(len(G),len(i))) for idx in [i,j,l]]
    def fn(x):
        z=np.exp(1j*(x.reshape(-1,g.n,3)@G.T))
        r=z.sum(1);s=(z*S).sum(1) if css else r
        u=r[:,i];v=s[:,j];w=s[:,l]
        U=(mats[0]@(v*w).T).T
        V=(mats[1]@(u*w).T+mats[2]@(u*v).T).T
        val=(r*U).real.sum(1)
        grad=-(z*(U[:,None,:]+(S if css else 1)*V[:,None,:])).imag@G
        return np.column_stack([val,grad.reshape(len(x),-1)])
    return fn
def compare(tag):
    item=tag.split('-')[0]
    g,v,c=start(item);key=65 if g.r==90 else 50
    f=Path('../g%d.npz'%key)
    p=dict(np.load(f));np.testing.assert_array_equal(p['base'],g.p)
    w=dict(np.load(out/(tag+'.npz')))
    a=np.load(cache/('walk'+tag+'.npz'));x=a['x'][:,::2].copy();e=a['e'].reshape(32,1280)[:,::2].flatten();h=x.shape[:2]
    y=x.reshape(-1,42)
    z=amplitude(g,y,w['field'])
    d=np.empty((len(y),45));par=np.r_[g.p,np.zeros(4),g.r*g.L/2];u=np.r_[p['node'],p['node_ext']]
    ext.nodes(14,g.r,par.ctypes.data,len(y),y.ctypes.data,1,u.ctypes.data,d.ctypes.data)
    terms=[geom(g,False,p['bisp'])]
    if 'bisp_css' in p:terms.append(geom(g,True,p['bisp_css']))
    diffs=[]
    for t in chunks(x,256):
        b=sum(fn(t) for fn in terms)
        r=raw(g,t)
        def field(C):
            q=r.transpose(0,2,1)@C[:-1]+b
            q[:,0],D=limit(q[:,0]+C[-1],6)
            q[:,1:]*=D[:,None]
            return q
        o=contract(r,w['field'],6)
        diffs.append(np.stack([field(p['field'])-o,field(p['field']+w['field']-c)-o],1))
    delta=np.vstack(diffs)
    l=z[:,0]+d[:,0]+delta[:,0,0]
    fn=grok.make(instance(g))
    err=max(abs(l[::h[1]]-np.array([fn(p,g.r*t)[1] for t in x[:,0]])))
    assert err<1.e-6,err
    k=5e5/g.n/g.r**2
    ref=np.stack([np.ones_like(e),e],1).reshape(*h,2)
    def tab(wt,E):return np.stack([wt,wt*E],1).reshape(*h,2)
    cost=k*(delta[:,:,1:]**2).sum(2)
    wt=np.exp(2*(l-z[:,0]-dets(g,y,w['node'],dress)[:,0,0]))
    E=z[:,4]*1e6/g.n/g.r-k*(z[:,2]+d[:,2]+((z[:,6:]+d[:,3:])**2).sum(1))+cost[:,0]
    pr=tab(wt,E)
    wh=np.exp(2*delta[:,1,0]);mix=tab(wh,e+cost[:,1])
    ans=dict(pr=key,sha256=sha256(f.read_bytes()).hexdigest(),err=err,vsPR=pair(pr,ref),mixOverCurrent=pair(ref,mix),mixOverPR=pair(pr,mix),ess=[q.mean()**2/(q*q).mean() for q in (wt,wh)])
    combo=dict(p,node=w['node'],node_ext=np.zeros(6),field=p['field']+w['field']-c)
    err2=max(abs(np.array([fn(combo,g.r*t)[1] for t in x[:,0]])-np.array([tested.make(instance(g))(w,g.r*t)[1] for t in x[:,0]])-delta[::h[1],1,0]))
    assert err2<1e-6,err2
    ans['mix_err']=err2
    np.savez(out/('combined-'+tag+'.npz'),**combo)
    print(tag,ans,flush=True)
    (out/'data'/('compare'+tag+'.json')).write_text(json.dumps(ans,indent=1))
if __name__=='__main__':
    for tag in sys.argv[1:]:compare(tag)
