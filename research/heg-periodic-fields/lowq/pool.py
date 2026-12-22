"""Four equal-size proposals, independent chain groups by state. No reweighting across twists."""
from window import *
def pool(j):
    log=np.load(cache/('cross'+str(j)+'.npz'))['log']
    data=[];band=[]
    for r in range(30,34):
        z=np.load(cache/('omegadens128_'+str(r)+'_'+str(j)+'.npz'))
        s=z['spin'];l=s[:,:,:5].sum(-1);h=s[:,:,5:].sum(-1);c=z['charge'][:,:,:5].sum(-1)
        data.append(np.concatenate([z['sb'],z['cb'],np.stack([l.real,l.imag,h.real,h.imag,abs(l)**2,z['dis'],c.real,c.imag],-1)],-1))
    Y=np.array(data)
    def solve(idx):
        t=log[:,idx].reshape(-1,4);x=Y[:,idx].reshape(-1,Y.shape[-1])
        u=np.exp(t-t[:,:1])
        f=np.ones(4)
        for it in range(100):
            a=u/(u/f).sum(1,keepdims=True)
            b=a.mean(0);b=b/b[0]
            if abs(f-b).max()<1.e-12:break
            f=b
        assert it<99
        W=a/a.mean(0)
        Z=W.T@x/len(x)
        s=Z[:,10]+1j*Z[:,11];c=Z[:,16]+1j*Z[:,17]
        Z[:,14]=128*(Z[:,14]-abs(s)**2)
        Z[:,15]=128*(Z[:,15]-(1-4/128)*abs(s)**2-abs(c+s)**2/(4*64*63)-abs(c-s)**2/(4*64**2))
        return Z[:,:16],1/(W**2).mean(0)
    z,ess=solve(slice(None))
    print(j,ess,flush=True)
    return np.stack([z]+[solve(np.arange(16)!=i)[0] for i in range(16)]),ess
def main():
    (a,ea),(b,eb)=map(pool,[0,1])
    names=['s1','sUnder1','sMid','sUpper','sTri','c1','cUnder1','cMid','cUpper','cTri','lowRe','lowIm','highRe','highIm','chi','disjoint']
    z=(a+b)/2;z[:,:,10:14]=b[:,:,10:14]-a[:,:,10:14]
    h=dict(level=est(z),slope=est(z[:,3]-z[:,0]),middle=est((z[:,1]+z[:,2]-z[:,0]-z[:,3])/2),peak32=est(z[:,2]-(z[:,1]+z[:,3])/2))
    for i,k in enumerate(names):print(k,*[np.round(h[t][i],7) for t in ['slope','middle','peak32']])
    write('pool128',dict(keys=names,ess=[ea,eb],**h))
if __name__=='__main__':main()
