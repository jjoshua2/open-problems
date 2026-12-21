from screen import *
from triangle import features
def check():
    item='14_30-2';seed=9214030
    g,v,c,*_=bank(item)
    x,t,fn=drawnew(g,v,c,seed,32,1536)
    h=x.shape[:2]
    e,kin,sg,l,G,_=details(g,x,c,v)
    np.savez(cache/'checkQ',x=x,e=e,G=G)
    print('fresh',descr(e.reshape(h)),rh(l.reshape(h)),flush=True)
    K=5e5/g.n/g.r**2
    fit=json.load(open(out/'data'/('triangle'+item+'.json')))['fits']['both']
    vals=[]
    for b in chunks(x,192):
        F=features(g,b)[0].transpose(0,2,1)@fit['w']
        F[:,0]+=fit['offset']
        A=raw(g,b).transpose(0,2,1)@c[:-1]
        A[:,0]+=c[-1]
        def capped(m):
            a,b=limit(m[:,0],6)
            return np.column_stack([a,b[:,None]*m[:,1:]])
        vals.append(capped(A+F)-capped(A))
    d=np.vstack(vals)
    def tab(w,y):return np.stack([w,w*y],1).reshape(*h,2)
    base=tab(np.ones_like(e),e)
    tri=tab(np.exp(2*d[:,0]),e+K*(d[:,1:]**2).sum(1))
    a=dict(seed=seed,energy=descr(e.reshape(h)),logrh=rh(l.reshape(h)),gap=se((e-kin).reshape(h)),accept=t[1],triangle=pair(base,tri))
    data=json.load(open(dest/('quad'+item+'.json')))['results']
    z0=dets(g,x,v,dress)[:,0]
    for key in ['node','charge','spin']:
        step=np.array(data[key]['step'])[23:27]
        z=detq(g,x,np.r_[v,step])[:,0]
        w=np.exp(2*(z[:,0]-z0[:,0]))
        dg=z[:,3:]-z0[:,3:]
        E=e-K*(z[:,2]-z0[:,2]+((2*G+dg)*dg).sum(1))
        st=tab(w,E)
        joint=tab(w*np.exp(2*d[:,0]),E+K*(d[:,1:]**2).sum(1))
        a[key]=dict(gain=pair(base,st),over_tri=pair(tri,joint),combined=pair(base,joint),ess=w.mean()**2/(w*w).mean(),flips=int((z[:,1]!=z0[:,1]).sum()),split=[pair(u,b) for u,b in zip(np.split(tri,2,1),np.split(joint,2,1))])
        print(key,a[key],flush=True)
    (dest/'fresh.json').write_text(json.dumps(a,indent=1))
if __name__=='__main__':check()
