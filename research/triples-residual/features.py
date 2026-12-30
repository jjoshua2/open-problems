"""Parent-relative pair and triple functions with explicit continuum derivatives."""
from pathlib import Path
import itertools,json,hashlib
import numpy as np

OLD=Path(__file__).resolve().parent.parent/'trained-hole-triples'
class Basis:
    def __init__(self,pr):
        self.pr=str(pr)
        parent=json.loads((OLD/'parents.json').read_text())[self.pr]
        self.hub=self.pr=='421'
        self.d=3 if self.pr in ('340','602') else 2
        self.n=25 if self.hub else (9 if self.d==2 else 7)
        self.sites=64 if self.hub else self.n*2
        self.rs=1 if self.hub else float(parent['id'].split('_')[-1])
        self.L=8. if self.hub else self.rs*(self.sites*(np.pi if self.d==2 else 4*np.pi/3))**(1/self.d)
        self.dk=2*np.pi/self.L
        f='data/'+self.pr+'-diag.npz'
        self.digest=hashlib.sha256((OLD/f).read_bytes()).hexdigest()
        assert self.digest==json.loads((OLD/'crosschecks.json').read_text())[self.pr]['files'][f]['sha256']
        q=np.load(OLD/f)
        self.k=q['ks']
        self.center=float(q['center'])
        # Retain the earlier screened direction, split by angle of the two transfers.
        self.old=[]
        for t in q['terms']:
            vec=np.rint(self.k[t[1:3].astype(int)]/self.dk).astype(int)
            if self.hub:
                # Use periodic shortest representatives. The Nyquist component
                # has ambiguous orientation and contributes zero to this split.
                vec=(vec+4)%8-4
                vec[vec==-4]=0
            self.old.append(int(np.sign(vec[0]@vec[1])))
        self.parts=[q['terms'][np.array(self.old)==i] for i in sorted(set(self.old))]
        if self.hub:
            p=np.array([(i%8,i//8) for i in range(64)])
            self.waves=np.exp(1j*p@self.k.T)
            dx=(p[:,None]-p+4)%8-4
            self.tables=[((dx**2).sum(2)==s).astype(float) for s in [1,2,4,5,8]]
            self.v=dx*self.tables[0][:,:,None]
        else:
            levels=[1,2,4,5,8,9,10,13] if self.d==2 else [1,2,3,4,5,6,8]
            grid=np.array(list(itertools.product(range(-4,5),repeat=self.d)))
            self.grid=[]
            for j in levels:
                k=grid[(grid**2).sum(1)==j]
                self.grid.append(k[:len(k)//2]*self.dk)
    def screened(self,r,grad):
        if self.hub:
            rho=r@self.waves
        else:
            ph=np.exp(1j*(r.reshape(-1,2,self.n,self.d)@self.k.T))
            rho=ph.sum(2)
        for group in self.parts:
            R,G,H,W=group[:,:4].astype(int).T
            w=group[:,4]
            y=0.
            if grad:g=np.zeros_like(rho)
            for i in range(2):
                a,b=rho[:,i],rho[:,1-i]
                z=w*(b[:,G]*b[:,H]-b[:,W])
                y=y+(a[:,R]*z).sum(1)
                if grad:
                    for j,h in enumerate(R):
                        g[:,i,h]+=z[:,j]
                        c=w[j]*a[:,h]
                        g[:,1-i,G[j]]+=c*b[:,H[j]]
                        g[:,1-i,H[j]]+=c*b[:,G[j]]
                        g[:,1-i,W[j]]-=c
            assert np.max(abs(y.imag))<1e-7
            yield y.real,((1j*ph*g[:,:,None,:])@self.k).real.reshape(r.shape) if grad else None
    def gas(self,x,grad=True):
        vals={};grads={}
        n=self.n
        def add(name,v,g=None):
            vals[name]=v
            if grad:grads[name]=g
        z=np.repeat([1.,-1.],n)[None,:,None]
        for j,k in enumerate(self.grid):
            ph=np.exp(1j*(x@k.T))
            for a,t in [('charge',1),('spin',z)]:
                w=ph*t; r=w.sum(1)
                add('p_'+a+str(j),np.sum(abs(r)**2,1),
                    -2*(w*r[:,None,:].conj()).imag@k if grad else None)
        # Distinct neighbors at three periodic length scales. The gradient
        # includes both endpoints of each directed displacement.
        arg=(x[:,:,None]-x[:,None])*self.dk
        sn=np.sin(arg);cs=np.cos(arg)
        r2=2*(1-cs).sum(-1)/self.dk**2
        same=np.equal.outer(np.arange(2*n)//n,np.arange(2*n)//n)
        masks=[same&~np.eye(2*n,dtype=bool),~same]
        def pack(v):return v.sum(2)-v.sum(1)
        for q,width in enumerate([.42,.85,1.6]):
            s=width*self.rs
            w=np.exp(-.5*r2/s**2)
            f=[w*m for m in masks]
            df=[-t[...,None]*sn/(self.dk*s*s) for t in f]
            for i in range(2):
                add('p_rad%d%d'%(q,i),f[i].sum((1,2)),pack(df[i]) if grad else None)
            for ang in (0,1):
                v=[t[...,None]*(sn/(s*self.dk) if ang else 1) for t in f]
                sums=[t.sum(2) for t in v]
                def derive(i,other):
                    if ang:
                        return (df[i]*(other*sn).sum(-1,keepdims=True)/(s*self.dk)
                                +f[i][...,None]*other*cs/s)
                    return df[i]*other
                for i,j in [(0,0),(0,1),(1,1)]:
                    back=sums[j][:,:,None,:]-v[j] if i==j else sums[j][:,:,None,:]
                    y=(v[i]*back).sum((1,2,3))*(.5 if i==j else 1)
                    g=None
                    if grad:
                        u=derive(i,back)
                        if i!=j:u+=derive(j,sums[i][:,:,None,:])
                        g=pack(u)
                    add('t_local%d%d%d%d'%(q,ang,i,j),y,g)
        for i,(v,g) in enumerate(self.screened(x,grad)):add('t_motion%d'%i,v,g)
        keys=sorted(vals)
        return keys,np.stack([vals[k] for k in keys],1),np.stack([grads[k] for k in keys],-1) if grad else None
    def lattice(self,x):
        # x contains two occupation vectors, down then up. Every
        # expression is invariant under interchanging the two spins.
        x=x.reshape(-1,2,64).astype(float)
        a,b=x[:,0],x[:,1]
        c=a+b; m=a-b; doc=a*b
        v={'p_double':doc.sum(1)}
        h=[]
        for j,s in enumerate(self.tables):
            y=c@s;z=m@s
            v['p_charge'+str(j)]=(c*y).sum(1)
            v['p_spin'+str(j)]=(m*z).sum(1)
            if j<3:
                v['t_double'+str(j)]=(doc*y).sum(1)
                v['t_cc'+str(j)]=(c*(y*y-y-2*(doc@s))).sum(1)
                v['t_ss'+str(j)]=(c*(z*z-y+2*(doc@s))).sum(1)
                v['t_cs'+str(j)]=(m*(z*y-z)).sum(1)
            if j<2:h.append((y,z))
        (y,z),(w,r)=h
        v['t_mixed_charge']=(c*y*w).sum(1)
        v['t_mixed_spin']=(c*z*r).sum(1)
        v['t_mixed_bond']=(m*(y*r+z*w)).sum(1)
        for j in range(2):
            dc=c@self.v[:,:,j];ds=m@self.v[:,:,j]
            nb=abs(self.v[:,:,j])
            for key,val in [('a',c*(dc*dc-(c+2*doc)@nb)),
                            ('b',c*(ds*ds-(c-2*doc)@nb)),
                            ('c',m*(dc*ds-m@nb))]:
                k='t_angle_'+key
                v[k]=v.get(k,0.)+val.sum(1)
        for i,(q,_) in enumerate(self.screened(x,False)):v['t_motion%d'%i]=q
        keys=sorted(v)
        return keys,np.stack([v[k] for k in keys],1)
