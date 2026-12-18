"""Joint smooth spectral and local residual on a corrected 3D distribution."""
from energy import *
from study import fit,chunks
from confirm import stats
from wavelength import libp,product
from back3 import spectrum
norms=[1,2,3,4,5,6,8,9,10,11,12,13]
def terms(g,x):
    x=np.ascontiguousarray(x).reshape(-1,42)
    h=modes(g,x,6)
    k=2*np.pi/g.L
    freq=np.zeros((len(x),len(norms),43))
    idx=np.array([q for q in product(range(-3,4),repeat=3) if q>(0,0,0)],dtype=np.int32)
    for l,m in enumerate(norms):
        p=idx[(idx*idx).sum(1)==m]
        w=np.ones(len(p));z=np.zeros((len(x),43))
        libp.waves(I(3),I(14),R(k),I(len(x)),P(x.ctypes.data),I(len(p)),P(p.ctypes.data),P(w.ctypes.data),P(z.ctypes.data))
        freq[:,l]=z
    # Allow removal of the two old limiters, to first order in the new layer.
    v=h.transpose(0,2,1)@donor3(g.r,6)[:-1]
    t=v[:,0]+donor3(g.r,6)[-1]
    f=1+(t/1.5)**6
    v[:,0]=t*f**(-1/6)
    v[:,1:]*=f[:,None]**(-7/6)
    return np.concatenate([h,freq,v[:,None],spectrum(g,x)[:,None]],1)

def train3(r):
    item=f'14_{r}'
    g,c,o,s=init(item)
    y=np.load(cache/f'wave{item}.npy')
    e=np.load(cache/f'truth{item}.npz')['local']
    m=16
    F=[];Q=[]
    for a in chunks(y[:m],1024):
        z=terms(g,a[:,7:]);F.append(z[:,:,0].copy())
        Q.append((z[:,:,1:]@z[:,:,1:].transpose(0,2,1))*(5e5/g.n/g.r**2))
    d=np.vstack(F),np.vstack(Q),e[:m].flatten()
    V=[i for i in range(32) if i%8<5];H=list(range(32,44))
    sets={'spectrum':H,'local':list(range(32)),'both':V+H,'all':list(range(44)),
          'linearize':list(range(46)),'two': [44,45]}
    models={k:fit(d,idx=idx)[0] for k,idx in sets.items()}
    save('residual_'+item,{k:v.tolist() for k,v in models.items()})
    evaluate(g,y[m:,:,7:],e[m:],models,'screen_'+item)
def evaluate(g,x,e,models,name):
    y=np.zeros((*x.shape[:2],7))
    y[:,:,0]=np.cos(x[:,:,0]*2*np.pi/g.L);y[:,:,5]=e;y[:,:,6]=1
    C=np.column_stack(list(models.values()))
    L=[]
    for a in chunks(x,1024):
        z=terms(g,a).transpose(0,2,1)@C[:-1]
        t=z[:,0]+C[-1];f=1+(t/1.5)**6
        L.append(np.stack([t*f**(-1/6),5e5/g.n/g.r**2*(z[:,1:]**2).sum(1)*f**(-7/3)],2))
    u=np.vstack(L).reshape(*e.shape,-1,2)
    a=stats(g,y,np.concatenate([np.zeros_like(u[:,:,:1]),u],2),['current']+list(models))
    # y here contains a coordinate mode and local energy only.
    a.pop('accept_min');a.pop('sampling_primary')
    a['rhat_energy_and_mode']=a.pop('rhat')
    print(name,np.round(a['all_energy'],4),np.round(a['weights_ess'],3),a['by_trial']['linearize']['current'],flush=True)
    save(name,a)
def confirm():
    g,c,o,s=init('14_90')
    m={k:np.array(v) for k,v in json.load(open(out/'residual_14_90.json')).items()}
    m['tie']=m['linearize'].copy()
    old=np.load(cache/'wave14_90.npy')[:16,:,7:].reshape(-1,42)
    avg=np.vstack([terms(g,a)[:,44:46,0] for a in chunks(old,1024)]).mean(0)
    m['tie'][-1]+=(m['tie'][44:46]+1)@avg
    m['tie'][44:46]=-1
    save('tied',{k:v.tolist() for k,v in m.items() if k=='tie'})
    x=np.load(cache/'rw441000.npy');e=np.load(cache/'local441000.npy')
    evaluate(g,x,e,m,'confirm_14_90')
if __name__=='__main__':
    for q in sys.argv[1:]:
        confirm() if q=='test' else train3(int(q))
