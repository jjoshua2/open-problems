from iterate import *
def run(item,j):
    g,v,c=start(item)
    prev=np.load(cache/('total'+item+str(j-1)+'.npy'))
    v=v+prev[:23];c=c+prev[23:]
    st=np.load(cache/('next'+str(j)+item+'.npz'))
    z=np.load(cache/('walk'+item+'-'+str(j-1)+'.npz'))
    x=z['x'][16:,::4];e=z['e'].reshape(32,-1)[16:,::4].flatten()
    G=z['G'].reshape(32,1280,-1)[16:,::4].reshape(len(e),-1)
    cand={k+'_'+str(s):st[k]*s for k in ['1','8'] for s in [.125,.25,.5,1.]}
    r,t=evals(g,x,e,G,v,[v+a[:23] for a in cand.values()],dress)
    def field(c):return calc(g,x,c) if g.d==3 else layer(g,c,6,x)
    base=field(c)
    for i,a in enumerate(cand.values()):
        d=field(c+a[23:])-base
        r[:,i]*=np.exp(d[:,0]);t[:,i]+=5e5/g.n/g.r**2*(d[:,2:]**2).sum(1)
    res=report(x,e,r,t,cand)
    print(item,[(k,np.round([*q['gain'],q['ess']],4).tolist()) for k,q in res.items()],flush=True)
    (out/'data'/('line'+item+('' if j==2 else '-'+str(j))+'.json')).write_text(json.dumps(res,indent=1))
if __name__=='__main__':
    for i in sys.argv[1:]:run(i,2)
