"""Replace eight shell coefficients with p times one power of the wave number."""
from shells import *
def run(item):
    g,y=dataset(item)
    K=5e5/g.n/g.r**2
    F=[];Q=[]
    for a in chunks(y[:12],128):
        z=features2(g,a[:,7:]);F.append(z[:,:,0].copy())
        Q.append((z[:,:,1:]@z[:,:,1:].transpose(0,2,1))*K)
    d=np.vstack(F),np.vstack(Q),y[:12,:,5].flatten()
    old=json.load(open(root/f'checks/shells_{item}.json'))['coeff']
    models={k:np.array(old[k]) for k in ('local','joint','scale')}
    s=np.sqrt([1,2,4,5,8,9,10,13])
    v=np.r_[np.zeros(32),g.p[32:40]]
    w=np.r_[np.zeros(32),g.p[32:40]*s]
    B=np.eye(40)[:,indices(g,list(range(8)))]
    for name,A in [('slope',[w]),('affine',[v,w])]:
        models[name]=fit(d,basis=np.column_stack([B]+A))[0]
    C=np.stack(list(models.values()),axis=1)
    # Fixed budget and independent seed for the new paired comparisons.
    yy=g.draw(seed=251000,chains=24,count=512,burn=1000)
    L=[]
    for a in chunks(yy,128):
        z=features2(g,a[:,7:]).transpose(0,2,1)@C[:-1]
        f=z[:,0]+C[-1];h=1+(f/1.5)**6
        L.append(np.stack([f*h**(-1/6),K*(z[:,1:]**2).sum(1)*h**(-7/3)],2))
    D=np.vstack(L).reshape(*yy.shape[:2],-1,2)
    ans=stats(g,yy,np.concatenate([np.zeros_like(D[:,:,:1]),D],2),['base']+list(models))
    ans['coeff']={k:v.tolist() for k,v in models.items()}
    ans['alpha']=-models['slope'][32]/g.p[32]
    print(item,ans['alpha'],[(k,round(b['local']['gain'],3),round(b['local']['se'],3)) for k,b in ans['by_trial'].items()],np.round(ans['weights_ess'],3),flush=True)
    json.dump(ans,open(root/f'checks/slope_{item}.json','w'),indent=1)
if __name__=='__main__':
    for item in sys.argv[1:]:run(item)
