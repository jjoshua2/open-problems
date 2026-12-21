"""Quadratic local solve for a product of a nodal tangent and amplitude. Validate actual nodes."""
from node import bank,detq,start,audit
from solve import *
def evaluate(tag):
    g,v,c=start('26_30') if tag=='fresh26' else bank('14_30-2')[:3]
    v=np.r_[v,np.zeros(4) if tag=='fresh26' else np.load('order/tcs14_30.npz')['quad'],0.,0.]
    x=coords(tag)[0]
    F,C,Q,E,W=unpack(tag)
    z=np.load(cache/('tensor'+tag+'.npz'))
    O,T,G,Z=(z[k] for k in ('O','T','G','z'))
    amps=[0,1,2,7,8,13,14,15,20,21]
    m=len(x)//2;h=(E.shape[0]//2,E.shape[1]);w=W[:m]/W[:m].sum()
    e=E.ravel();E0=e[:m]-w@e[:m]
    F=F[:,amps];mu=w@F[:m];F-=mu;C=C[:,amps];Q=Q[:,amps][:,:,amps]
    o=O[:m]-w@O[:m];t=T[:m];f=F[:m];c=C[:m]
    k=5e5/g.n/g.r**2
    Hnn=(o.T*w)@(o*E0[:,None]+t)
    Hna=((2*E0[:,None]*o+t).T*w)@f+2*(o.T*w)@c
    Haa=np.einsum('b,bij->ij',w,Q[:m])+2*(f.T*w)@(f*E0[:,None]+2*c)
    H=np.block([[Hnn,Hna],[Hna.T,Haa]]);H=(H+H.T)/2
    b=np.r_[w@(E0[:,None]*o+.5*t),w@(E0[:,None]*f+c)]
    def tab(w,t):return np.stack([w,w*t],1).reshape(*h,2)
    base=tab(W[m:],e[m:]);results={};tabs={};store={}
    def test(key,step,pred):
        nd=step[:4];a=step[4:]
        dv=np.eye(29)[[24,26,27,28]].T@nd
        if tuple(nd) not in store:
            z0=Z[m:];z1=detq(g,x[m:],v+dv)[:,0] if np.any(dv) else z0
            dg=z1[:,3:]-z0[:,3:]
            store[tuple(nd)]=(np.exp(2*(z1[:,0]-z0[:,0])),e[m:]-k*(z1[:,2]-z0[:,2]+((2*G[m:]+dg)*dg).sum(1)),int((z0[:,1]!=z1[:,1]).sum()))
        r,u,flips=store[tuple(nd)]
        ratio,p=gate(F[m:]@a,'fifth')
        y=u+2*p*(C[m:]@a)+p*p*np.einsum('i,bij,j->b',a,Q[m:],a)
        R=W[m:]*r*ratio
        tab1=tab(R,y);tabs[key]=tab1
        results[key]=dict(pred=pred,gain=diff(base,tab1),ess=R.mean()**2/(R*R).mean(),max=R.max()/R.mean(),flips=flips,node=nd.tolist(),amp=a.tolist(),
            time=[diff(p,q) for p,q in zip(np.split(base,2,1),np.split(tab1,2,1))])
    for key,inds in [('amp',[]),('s',[0,1]),('cs',[2,3]),('all',[0,1,2,3])]:
        for joint in [False,True]:
            if not inds and not joint:continue
            idx=inds+(list(range(4,len(H))) if joint else [])
            A=H[idx][:,idx];sc=np.sqrt(np.diag(A))
            R=A/sc[:,None]/sc
            u,V=np.linalg.eigh(R)
            step=np.zeros(len(b));step[idx]=-(V@((V.T@(b[idx]/sc))/np.maximum(u,.001)))/sc
            test(key+('joint' if joint else ''),step,float(-2*b@step-step@H@step))
    for key in ['s','cs','all']:
        results[key+'joint']['overAmp']=diff(tabs['ampjoint'],tabs[key+'joint'])
    print(tag,[(j,np.round(v.get('overAmp',v['gain']),4).tolist()) for j,v in results.items()],flush=True)
    out=dict(test=audit('26_30' if tag=='fresh26' else '14_30-2'),mu=mu.tolist(),amps=amps,results=results)
    (dest/('tensor'+tag+'.json')).write_text(json.dumps(out,indent=1))
if __name__=='__main__':
    for tag in sys.argv[1:]:evaluate(tag)
