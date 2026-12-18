"""Return projection. Compare against each actual Grok state on the same SJB draws."""
from study import *
from theory import features

def arrays(g,y):
    # Active 4-width pair and vector basis with Grok's whole angular Jastrow appended.
    return np.concatenate([modes(g,y,2,1),features(g,y,True)],axis=1)

def donor(g,r=30,blind=True):
    u=source(14,r)[:-1].reshape(5,11)[:4][:,[0,1,5,6,7]].copy()
    if g.n==g.u and blind:
        u[:,0]=(u[:,0]+u[:,1])/2
        u[:,2]=(u[:,2]+u[:,3]+2*u[:,4])/4
    return np.r_[u.ravel(),0.]
def project(K,v,ids):
    c=v.copy()
    c[ids]-=np.linalg.solve(K[np.ix_(ids,ids)],(K@v)[ids])
    return c
def compress(c,mu):
    return np.r_[c,-c@mu]
def learn(g,y):
    F=[];Q=[]
    for a in chunks(y,256):
        z=arrays(g,a[:,7:])
        F.append(z[:,:,0].copy())
        Q.append((z[:,:,1:]@z[:,:,1:].transpose(0,2,1))*(5e5/g.n/g.r**2))
    f=np.vstack(F);q=np.vstack(Q);e=y[:,:,5].flatten()
    K=q.mean(0);mu=f.mean(0)
    pairs=[i for i in range(20) if i%5<2 and (i%5==0 or g.n!=g.u)]
    old=np.eye(21)[-1]
    v=donor(g)
    w=project(K,v,pairs)
    p=project(K,old,pairs)
    z=project(K,v,pairs+[20])
    active=[i for i in range(21) if i==20 or g.u<g.n or i%5 in [0,2]]
    models={'project_old':compress(p,mu),'project_3d':compress(w,mu),
            'sum':compress(p+z,mu),'half':compress(p+.5*z,mu)}
    for name,cols in [
        ('only_old',[old]),('old_orthogonal',[p]),('three',[p,z]),
        ('donors',[p,z]+[project(K,donor(g,r),pairs+[20]) for r in [60,80]]),
        ('pairs',[old]+[np.eye(21)[i] for i in pairs]),
        ('pairs3d',[old,v]+[np.eye(21)[i] for i in pairs]),
        ('all',[np.eye(21)[i] for i in active])]:
        c,loss=fit((f,q,e),basis=np.stack(cols,1),cap=1.5)
        models[name]=c
    return models

def measure(g,y,models):
    C=np.stack(list(models.values()),1)
    ans=[]
    for a in chunks(y,256):
        z=arrays(g,a[:,7:])
        t=(z.transpose(0,2,1)@C[:-1]).transpose(0,2,1)
        v=t[:,:,0]+C[-1];h=1+(v/1.5)**6
        t[:,:,0]=v*h**(-1/6)
        t[:,:,1:]*=h[:,:,None]**(-7/6)
        t=np.concatenate([z[:,-1:],t],1)
        ans.append(np.stack([t[:,:,0],np.sum(t[:,:,1:]**2,2)*5e5/g.n/g.r**2],2))
    return np.vstack(ans).reshape(*y.shape[:2],-1,2)
def run(item):
    g,y=dataset(item)
    m=learn(g,y[:,:192])
    yy=bank(g,41000)[:,:192];D=measure(g,yy,m)
    a=compare(g,yy,D[:,:,1:],D[:,:,:1])
    row=np.subtract(a['energy'][1],a['all_energy'][2:])
    print(item,dict(zip(m.keys(),map(lambda x:round(float(x),2),row))),flush=True)
    json.dump(dict(models={k:v.tolist() for k,v in m.items()},stats=a),open(root/f'pre/{item}.json','w'),indent=1)
if __name__=='__main__':
    for item in sys.argv[1:]:run(item)
