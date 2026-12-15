# SPDX-License-Identifier: Apache-2.0
"""JAX verifier adapter. Learnable backflow projection and angular Jastrow."""
import numpy as np
import jax
import jax.numpy as j

def build_reference(instance):
 p=instance['params']
 if (instance['model'],instance['lattice'],int(p['N_up']),int(p['N_dn']),float(p['rs']),p.get('twist','Gamma'))!=('HEG2D','square',13,13,50.,'Gamma'):raise ValueError('wrong instance')
 n=26;L=np.sqrt(n*np.pi)*50;spin=j.arange(n)<13;same=spin[:,None]==spin[None,:];off=~j.eye(n,dtype=bool);iu=np.triu_indices(n,1)
 k=j.asarray(2*np.pi*np.array([(0,1),(1,0),(1,-1),(1,1),(0,2),(2,0)],float));gs=[];sh=[];shells=(1,2,4,5,8,9,10,13)
 for a in range(-4,5):
  for b in range(-4,5):
   if a*a+b*b in shells and (a>0 or (a==0 and b>0)):gs.append([a,b]);sh.append(shells.index(a*a+b*b))
 g=j.asarray(2*np.pi*np.array(gs,float));sh=j.asarray(sh);centers=j.asarray([.18,.55,1.05,1.8,3.,5.]);widths=j.asarray([.23,.34,.50,.75,1.1,1.6]);beta=j.asarray([.35,1.,2.8])
 def cutoff(t,c):return j.where(t<1,(t-1)**3*j.sum(c*t[...,None]**j.arange(c.shape[-1]),axis=-1),0.)
 def one(p,x):
  x=x.reshape(n,2)/L;d=x[:,None,:]-x[None,:,:];dm=d-j.round(d);t=2*j.sqrt(j.where(off,j.sum(dm*dm,axis=-1),1.));u=cutoff(t,j.where(same[...,None],p['uc'][0],p['uc'][1]));eta=cutoff(t,j.where(same[...,None],p['ec'][0],p['ec'][1]));F=j.sum(j.where(off,eta,0.)[...,None]*dm,axis=1);y=x+F
  ph=x@g.T;co=j.cos(ph);si=j.sin(ph);sp=j.where(spin,1.,-1.)[:,None];rho2=co.sum(0)**2+si.sum(0)**2;rs2=(sp*co).sum(0)**2+(sp*si).sum(0)**2;pp=p['p'];log=j.sum(u[iu])+j.sum(pp[sh]*(rho2-n))+j.sum(pp[8+sh]*(rs2-n))+.5*pp[16]*j.sum(F*F)
  s=n*j.sum(j.sin(j.pi*d)**2,axis=-1)/j.pi**2;f=.5*j.exp(-.5*((s[...,None]-centers)/widths)**2);q=j.concatenate((j.sum(j.where((same&off)[...,None],f,0.),1),j.sum(j.where((~same&off)[...,None],f,0.),1)),1);log+=j.sum(j.tanh(q@p['w']+p['bb'])@p['a'])
  ff=j.exp(-s[...,None]*beta);uv=j.sin(2*j.pi*d)/(2*j.pi);v=ff[...,None]*uv[:,:,None,:];v=j.concatenate((j.sum(j.where((same&off)[...,None,None],v,0.),axis=1),j.sum(j.where((~same&off)[...,None,None],v,0.),axis=1)),axis=1);h=j.concatenate((j.ones((n,1)),j.tanh(q@p['proj']+p['bias'])),axis=1);y=y+j.sum(v*(h@p['bc'].T)[...,None],axis=1)
  gram=n*j.einsum('ica,ida->cd',v,v)
  log+=j.dot(gram[np.triu_indices(6)],p['theta'])
  sign=1.
  for ys in (y[:13],y[13:]):
   ph=ys@k.T;mat=j.concatenate((j.ones((13,1)),j.cos(ph),j.sin(ph)),axis=1);ss,ll=j.linalg.slogdet(mat);sign*=ss;log+=ll
  return sign,log
 return lambda p,x:jax.vmap(lambda y:one(p,y))(x)


def build(instance):
    evaluate = build_reference(instance)
    shells = (1,2,4,5,8,9,10,13)
    q = np.asarray([(a,b) for a in range(-4,5) for b in range(-4,5)
                    if a*a+b*b in shells and (a>0 or (a==0 and b>0))])
    k = j.asarray(2*np.pi*q)
    mask = (np.sum(q*q,axis=1)[:,None]==shells).astype(float)
    scale = j.asarray(mask/mask.sum(0))
    length = np.sqrt(26*np.pi)*50
    spin = j.where(j.arange(26)<13,1.,-1.)[:,None]

    def apply(params,x):
        p = (k/j.linalg.norm(k,axis=1)[:,None])*(scale@params["flow"])[:,None]
        def inverse(v):
            v = v.reshape(26,2)/length
            def step(i,y):
                angle = y@k.T
                c,s = spin*j.cos(angle),spin*j.sin(angle)
                return v-(s*c.mean(0)-c*s.mean(0))@p
            return jax.lax.fori_loop(0,24,step,v).reshape(52)*length
        return evaluate(params,jax.vmap(inverse)(x))
    return apply
