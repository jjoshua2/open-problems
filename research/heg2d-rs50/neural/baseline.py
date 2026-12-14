# SPDX-License-Identifier: Apache-2.0
# CPU VMC evaluator; Slater-Jastrow-backflow basis and density-transferred
# initialization adapted from patunz/qmbl-heg2d (Apache-2.0). See README.
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1';os.environ['NUMBA_NUM_THREADS']='4'
import argparse, json, math, time, platform
import numpy as np
from scipy.special import erfc
from numba import njit, prange
N=26; M=13
K=2*np.pi*np.array([(0,1),(1,0),(1,-1),(1,1),(0,2),(2,0)],dtype=float)
SHELLS=(1,2,4,5,8,9,10,13)
g=[];sh=[]
for i in range(-4,5):
 for j in range(-4,5):
  if i*i+j*j in SHELLS and (i>0 or (i==0 and j>0)):
   g.append([i,j]);sh.append(SHELLS.index(i*i+j*j))
G=2*np.pi*np.array(g,dtype=float);SH=np.array(sh)
a=3.5;R=np.array([(i,j) for i in range(-2,3) for j in range(-2,3)],float)
rr=np.linalg.norm(R,axis=1);real_self=np.sum(erfc(a*rr[rr>0])/rr[rr>0])
rg=np.array([(i,j) for i in range(-7,8) for j in range(-7,8) if i>0 or (i==0 and j>0)],float)*2*np.pi
norm=np.linalg.norm(rg,axis=1);w=2*np.pi*erfc(norm/(2*a))/norm
CONST=N/2*real_self-N*a/np.sqrt(np.pi)-N*N*np.sqrt(np.pi)/a
keep=w>1e-15;RG=rg[keep];W=w[keep]
L=np.sqrt(N*np.pi)*50
@njit(cache=True,inline='always')
def poly(c,t):
 if t>=1.:return 0.
 v=0.
 for i in range(len(c)-1,-1,-1):v=v*t+c[i]
 return (t-1.)**3*v
@njit(cache=True)
def logpsi(x,uc,ec,p):
 y=x.copy();J=0.
 for i in range(N):
  for j in range(i):
   dx=x[i,0]-x[j,0];dy=x[i,1]-x[j,1];dx-=np.rint(dx);dy-=np.rint(dy)
   t=2*np.sqrt(dx*dx+dy*dy);s=int((i<M)!=(j<M));u=poly(uc[s],t);e=poly(ec[s],t);J+=u
   y[i,0]+=e*dx;y[j,0]-=e*dx;y[i,1]+=e*dy;y[j,1]-=e*dy
 J+=0.5*p[16]*np.sum((y-x)**2)
 for k in range(len(G)):
  re=0.;im=0.;rs=0.;is_=0.
  for i in range(N):
   ph=x[i,0]*G[k,0]+x[i,1]*G[k,1];co=np.cos(ph);si=np.sin(ph);re+=co;im+=si;sg=1. if i<M else -1.;rs+=sg*co;is_+=sg*si
  J+=p[SH[k]]*(re*re+im*im-N)+p[8+SH[k]]*(rs*rs+is_*is_-N)
 sign=1.
 for s in range(2):
  mat=np.ones((M,M))
  for i in range(M):
   for k in range(6):
    ph=y[s*M+i,0]*K[k,0]+y[s*M+i,1]*K[k,1];mat[i,k+1]=np.cos(ph);mat[i,k+7]=np.sin(ph)
  sg,l=np.linalg.slogdet(mat);sign*=sg;J+=l
 return sign,J
@njit(cache=True)
def potential(x):
 v=CONST
 for i in range(N):
  for j in range(i):
   dx=x[i,0]-x[j,0];dy=x[i,1]-x[j,1];dx-=np.rint(dx);dy-=np.rint(dy)
   for k in range(len(R)):
    xx=dx+R[k,0];yy=dy+R[k,1];r=np.sqrt(xx*xx+yy*yy);v+=math.erfc(a*r)/r
 for k in range(len(RG)):
  re=0.;im=0.
  for i in range(N):
   ph=x[i,0]*RG[k,0]+x[i,1]*RG[k,1];re+=np.cos(ph);im+=np.sin(ph)
  v+=W[k]*(re*re+im*im)
 return v
@njit(cache=True)
def energy_fd(x,uc,ec,p,L,h=0.0001):
 sg,l=logpsi(x,uc,ec,p);lap=0.
 for i in range(N):
  for j in range(2):
   old=x[i,j];x[i,j]=old+h;sp,lp=logpsi(x,uc,ec,p);x[i,j]=old-h;sm,lm=logpsi(x,uc,ec,p);x[i,j]=old
   lap+=(sp*sg*np.exp(lp-l)+sm*sg*np.exp(lm-l)-2.)/h**2
 return -lap/(2*L**2*N)+potential(x)/(L*N)
@njit(cache=True,inline='always')
def poly_d(c,t):
 if t>=1.:return 0.,0.,0.
 p=0.;d=0.;dd=0.
 for i in range(len(c)-1,-1,-1):
  dd=dd*t+2*d;d=d*t+p;p=p*t+c[i]
 z=t-1;return z**3*p,2*(3*z*z*p+z**3*d),4*(6*z*p+6*z*z*d+z**3*dd)
@njit(cache=True)
def kinetic_with_grad(x,u,c,p):
 y=x.copy();J=np.eye(2*N);ly=np.zeros(2*N);gj=np.zeros(2*N);lj=0.
 for i in range(N):
  for j in range(i):
   dx=x[i,0]-x[j,0];dy=x[i,1]-x[j,1];dx-=np.rint(dx);dy-=np.rint(dy);r=np.sqrt(dx*dx+dy*dy);t=2*r
   if t>=1.:continue
   s=int((i<M)!=(j<M));_,up,upp=poly_d(u[s],t);eta,ep,epp=poly_d(c[s],t)
   d=np.array([dx,dy]);lj+=2*(upp+up/r)
   for a in range(2):
    q=up*d[a]/r;gj[2*i+a]+=q;gj[2*j+a]-=q;y[i,a]+=eta*d[a];y[j,a]-=eta*d[a]
    v=2*(epp+3*ep/r)*d[a];ly[2*i+a]+=v;ly[2*j+a]-=v
    for b in range(2):
     v=ep*d[a]*d[b]/r
     if a==b:v+=eta
     J[2*i+a,2*i+b]+=v;J[2*j+a,2*j+b]+=v;J[2*i+a,2*j+b]-=v;J[2*j+a,2*i+b]-=v
 F=(y-x).ravel();JF=J-np.eye(2*N);w3=p[16];gj+=w3*(JF.T@F);lj+=w3*(np.sum(JF*JF)+np.dot(F,ly))
 for k in range(len(G)):
  re=0.;im=0.;rs=0.;is_=0.;cs=np.empty(N);ss=np.empty(N)
  for i in range(N):
   ph=x[i,0]*G[k,0]+x[i,1]*G[k,1];cs[i]=np.cos(ph);ss[i]=np.sin(ph);re+=cs[i];im+=ss[i];sg=1. if i<M else -1.;rs+=sg*cs[i];is_+=sg*ss[i]
  w=p[SH[k]];ws=p[8+SH[k]];k2=np.sum(G[k]**2);lj+=-2*k2*(w*(re*re+im*im-N)+ws*(rs*rs+is_*is_-N))
  for i in range(N):
   for a in range(2):
    sg=1. if i<M else -1.;gj[2*i+a]+=2*(w*(im*cs[i]-re*ss[i])+ws*sg*(is_*cs[i]-rs*ss[i]))*G[k,a]
 gy=np.zeros(2*N);H=np.zeros((2*N,2*N))
 for s in range(2):
  mat=np.ones((M,M));dmat=np.zeros((2,M,M));ddmat=np.zeros((2,2,M,M))
  for i in range(M):
   for k in range(6):
    ph=y[s*M+i,0]*K[k,0]+y[s*M+i,1]*K[k,1];co=np.cos(ph);si=np.sin(ph);mat[i,k+1]=co;mat[i,k+7]=si
    for a in range(2):
     dmat[a,i,k+1]=-si*K[k,a];dmat[a,i,k+7]=co*K[k,a]
     for b in range(2):
      ddmat[a,b,i,k+1]=-co*K[k,a]*K[k,b];ddmat[a,b,i,k+7]=-si*K[k,a]*K[k,b]
  inv=np.linalg.inv(mat);D=np.zeros((2,M,M))
  for a in range(2):D[a]=dmat[a]@inv
  for i in range(M):
   for a in range(2):
    ii=2*(s*M+i)+a;gy[ii]=D[a,i,i]
    for j in range(M):
     for b in range(2):
      jj=2*(s*M+j)+b;v=-D[a,i,j]*D[b,j,i]
      if i==j:
       for k in range(M):v+=ddmat[a,b,i,k]*inv[k,i]
      H[ii,jj]=v
 gx=J.T@gy+gj;lap=np.sum(H*(J@J.T))+np.dot(gy,ly)+lj
 return -0.5*(lap+np.dot(gx,gx))/(L*L*N),0.5*np.dot(gx,gx)/(L*L*N),gx
@njit(cache=True)
def kinetic(x,u,c,p):
 a,b,_=kinetic_with_grad(x,u,c,p);return a,b
@njit(cache=True)
def energy(x,u,c,p):
 k,kg=kinetic(x,u,c,p);return k+potential(x)/(L*N),kg

@njit(cache=True,parallel=True)
def measure(seeds, u,c,p,burn,n,thin,step):
 E=np.empty((len(seeds),n)); T=np.empty_like(E); Gk=np.empty_like(E); starts=np.empty((len(seeds),N,2)); ends=np.empty_like(starts); acc=np.empty(len(seeds)); moves=np.empty(len(seeds))
 for ch in prange(len(seeds)):
  np.random.seed(seeds[ch]);x=np.random.random((N,2));starts[ch]=x;_,l=logpsi(x,u,c,p);accepted=0;accepted_burn=0;delta=step
  for k in range(burn+n*thin):
   z=(x+np.random.normal(0.,delta,(N,2)))%1.;_,l1=logpsi(z,u,c,p)
   if np.log(np.random.random())<2*(l1-l):
    x=z;l=l1
    if k<burn:accepted_burn+=1
    else:accepted+=1
   if k<burn and (k+1)%200==0:
    delta*=np.exp(.18*(accepted_burn/200-.50));accepted_burn=0
   if k>=burn and (k-burn)%thin==0:
    j=(k-burn)//thin;t,gk=kinetic(x,u,c,p);v=potential(x)/(L*N);E[ch,j]=t+v;T[ch,j]=t;Gk[ch,j]=gk
  ends[ch]=x;acc[ch]=accepted/(n*thin);moves[ch]=delta
 return E,T,Gk,ends,acc,moves

def stats(x):
 # Independent chain means account for all within-chain serial correlation.
 cm=x.mean(axis=1);sem=float(cm.std(ddof=1)/np.sqrt(len(cm)));blocks={}
 for b in [10,20,50,100,200,400]:
  k=x.shape[1]//b
  if k>=2:
   v=x[:,:k*b].reshape(-1,b).mean(axis=1);blocks[str(b)]=float(v.std(ddof=1)/np.sqrt(len(v)))
 return {'mean':float(x.mean()),'chain_sem':sem,'block_sem':blocks,'sem':max([sem]+list(blocks.values())),'sd':float(x.std(ddof=1)),'first_half':float(x[:,:x.shape[1]//2].mean()),'second_half':float(x[:,x.shape[1]//2:].mean()),'chain_means':cm.tolist()}

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--state',default='checkpoint.npz');ap.add_argument('--seed',type=int,default=765044);ap.add_argument('--chains',type=int,default=64);ap.add_argument('--samples',type=int,default=1200);ap.add_argument('--burn',type=int,default=18000);ap.add_argument('--thin',type=int,default=32);ap.add_argument('--step',type=float,default=.008);ap.add_argument('--out',default='score');args=ap.parse_args(); z=np.load(args.state,allow_pickle=False);u,c,p=[np.asarray(z[k],dtype=np.float64) for k in ('uc','ec','p')]
 if len(p)==4:p=np.concatenate((p,np.zeros(13)))
 assert u.shape==(2,9) and c.shape==(2,8) and p.shape==(17,)
 assert np.allclose(-2*(u[:,1]-3*u[:,0])/L,[1/3,1],rtol=0,atol=1e-10)
 rng=np.random.default_rng(args.seed);seeds=rng.integers(1,2**31-1,args.chains);t0=time.monotonic();cpu=time.process_time();E,T,Gk,ends,acc,moves=measure(seeds,u,c,p,args.burn,args.samples,args.thin,args.step)
 result={'config':vars(args),'energy_hartree_per_electron':stats(E),'kinetic_laplacian':stats(T),'kinetic_gradient':stats(Gk),'kinetic_difference':stats(T-Gk),'variance_total_per_electron':float(E.var(ddof=1)*N),'acceptance_mean':float(acc.mean()),'acceptance_min':float(acc.min()),'step_mean':float(moves.mean()),'wall_seconds':time.monotonic()-t0,'cpu_seconds':time.process_time()-cpu,'hardware':platform.processor(),'n_parameters':49 if np.any(p[4:]) else 36}
 print(json.dumps(result,indent=2));open(args.out+'.json','w').write(json.dumps(result,indent=2)+'\n');np.savez_compressed(args.out+'.npz',energies=E,kinetic=T,kinetic_grad=Gk,ends=ends,acceptance=acc)
if __name__=='__main__':main()
