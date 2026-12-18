"""Joint vs isolated shell retuning on fixed Muse bases."""
from confirm import *
sl=ct.CDLL('./return/reciprocal.so')
sl.shells.argtypes=[ct.c_int,ct.c_double,ct.c_int,ct.c_void_p,ct.c_void_p]
sl.shells.restype=None
def features2(g,x):
    x=np.ascontiguousarray(x).reshape(-1,2*g.n)
    a=np.zeros((len(x),8,1+2*g.n))
    sl.shells(g.n,g.L,len(x),x.ctypes.data,a.ctypes.data)
    return np.concatenate([modes(g,x),a],axis=1)
def run(item):
    g,y=dataset(item);y=y[:12];F=[];Q=[];K=5e5/g.r**2/g.n
    for a in chunks(y,128):
        z=features2(g,a[:,7:]);F.append(z[:,:,0].copy())
        Q.append((z[:,:,1:]@z[:,:,1:].transpose(0,2,1))*K)
    d=np.vstack(F),np.vstack(Q),y[:,:,5].flatten()
    old=json.load(open(root/f'screen/{item}.json'))['2']['models']['all']
    active=indices(g,list(range(8)));shell=list(range(32,40))
    models={'local':np.r_[old[:-1],np.zeros(8),old[-1]]}
    V=np.eye(40)
    for name,idx in [('spectral',shell),('joint',active+shell)]:
        models[name]=fit(d,idx=idx)[0]
    # One-dimensional removal of the original eight-shell imprint
    v=np.r_[np.zeros(32),g.p[32:40]]
    models['scale']=fit(d,basis=np.column_stack([V[:,active],v]))[0]
    C=np.stack(list(models.values()),axis=1)
    yy=np.load(f'../banks/bigcheck{item}.npy')
    L=[]
    for a in chunks(yy,128):
        z=features2(g,a[:,7:]).transpose(0,2,1)@C[:-1]
        v=z[:,0]+C[-1];h=1+(v/1.5)**6
        L.append(np.stack([v*h**(-1/6),K*(z[:,1:]**2).sum(1)*h**(-7/3)],2))
    D=np.vstack(L).reshape(*yy.shape[:2],-1,2)
    ans=stats(g,yy,np.concatenate([np.zeros_like(D[:,:,:1]),D],2),['base']+list(models))
    ans['coeff']={k:v.tolist() for k,v in models.items()}
    print(item,[(k,round(b['local']['gain'],3),round(b['local']['se'],3)) for k,b in ans['by_trial'].items()],np.round(ans['weights_ess'],3),flush=True)
    json.dump(ans,open(root/f'checks/shells_{item}.json','w'),indent=1)
if __name__=='__main__':
    for item in sys.argv[1:]:run(item)
