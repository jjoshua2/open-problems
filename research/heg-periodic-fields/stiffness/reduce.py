from analyze import *
def reduce(tag):
    z=np.load(cache/('extended'+tag+'.npz'));n=int(z['n']);r=int(z['r']);e=z['e'];f=z['f'].reshape(*e.shape,-1)
    q=z['q'];w=np.load(cache/('ring'+tag+'.npy')).reshape(*e.shape,2,9)
    counts=w[:,:,:,0];raw=w[:,:,:,1]-w[:,:,:,2]
    m=len(counts);a=raw.mean(1)/counts.mean(1)
    L=2*((raw-counts*a[:,None,:])/counts.mean(1)[:,None,:])@[-1.,1.]
    g=(L[:,None,:]@f)[:,0,:]/f.shape[1]
    # 8+, local star indices 0..8,10,11 within each window.
    I=np.eye(31)
    v=-I[12]+.5*I[13]
    y=v+I[14]/3-I[17]/4
    z0=I[13]
    full=contract(g[:,8:30],q[:,8:30,8:30],n)[0]
    ret={}
    for key,u in dict(dipole=-I[12],quad=z0,simple=v,four=y,half=v-I[13]/6,optimal=I[30],pair=I[12:14],signed=I[11:14],mix=I[[12,13,14,17]],both=I[[12,13,23,24]],first=I[8:19],LR=I[5:8],s1=I[5],F=I[:4]).items():
        u=np.atleast_2d(u);s,b=contract(g@u.T,u@q@u.T,n)
        ret[key]=dict(cross=jk(s),ratio=jk(s/full),plugin=b[0])
        if len(u)==1:
            ret[key]['derivative']=jk(leave((g@u.T).ravel()))
            ret[key]['metric']=jk(leave((u@q@u.T).ravel())/n)
    ret['total']=jk(full)
    ret['gram']=(q.mean(0)[12:14,12:14]/n).tolist()
    ret['slopes']=estimates(leave(g[:,12:14]))
    ret['s1Slope']=jk(leave(g[:,5]))
    print(tag,np.round([ret[k]['ratio'][0] for k in ['dipole','quad','simple','four','pair','mix','optimal','LR']],3),np.round(ret['slopes'],2)[:,0],flush=True)
    (out/('reduced'+tag+'.json')).write_text(json.dumps(ret,indent=1))
if __name__=='__main__':
    for tag in sys.argv[1:]:reduce(tag)
