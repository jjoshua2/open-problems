# SPDX-License-Identifier: Apache-2.0
import evaluate as e
import evaluate as a
import numpy as np, time, json, argparse
from numba import njit, prange
from numpy.polynomial import Chebyshev, Polynomial
N=e.N;M=e.M;L=np.sqrt(N*np.pi)*50
UB=np.zeros((8,9));UB[0,:2]=[1,3]
for i in range(7): UB[i+1,2:2+i+1]=Chebyshev.basis(i,domain=[0,1]).convert(kind=Polynomial).coef
EB=np.zeros((8,8))
for i in range(8): EB[i,:i+1]=Chebyshev.basis(i,domain=[0,1]).convert(kind=Polynomial).coef
@njit(cache=True)
def derivatives(x,u,c,p):
 y=x.copy();O=np.zeros(49);D=np.zeros((2,8,N,2))
 for i in range(N):
  for j in range(i):
   dx=x[i,0]-x[j,0];dy=x[i,1]-x[j,1];dx-=np.rint(dx);dy-=np.rint(dy);t=2*np.sqrt(dx*dx+dy*dy)
   if t>=1:continue
   s=int((i<M)!=(j<M));eta=e.poly(c[s],t);y[i,0]+=eta*dx;y[j,0]-=eta*dx;y[i,1]+=eta*dy;y[j,1]-=eta*dy
   for k in range(8):
    O[s*8+k]+=e.poly(UB[k],t);v=e.poly(EB[k],t)
    D[s,k,i,0]+=v*dx;D[s,k,j,0]-=v*dx;D[s,k,i,1]+=v*dy;D[s,k,j,1]-=v*dy
 F=y-x;O[48]=0.5*np.sum(F*F)
 for ch in range(2):
  for k in range(8):O[16+ch*8+k]+=p[16]*np.sum(F*D[ch,k])
 for k in range(len(e.G)):
  re=0.;im=0.;rs=0.;is_=0.
  for i in range(N):
   ph=x[i,0]*e.G[k,0]+x[i,1]*e.G[k,1];co=np.cos(ph);si=np.sin(ph);re+=co;im+=si;sg=1. if i<M else -1.;rs+=sg*co;is_+=sg*si
  O[32+e.SH[k]]+=re*re+im*im-N;O[40+e.SH[k]]+=rs*rs+is_*is_-N
 for s in range(2):
  mat=np.ones((M,M));grad=np.zeros((M,M,2))
  for i in range(M):
   for k in range(6):
    ph=y[s*M+i,0]*e.K[k,0]+y[s*M+i,1]*e.K[k,1];co=np.cos(ph);si=np.sin(ph);mat[i,k+1]=co;mat[i,k+7]=si
    for a in range(2):grad[i,k+1,a]=-si*e.K[k,a];grad[i,k+7,a]=co*e.K[k,a]
  inv=np.linalg.inv(mat)
  for i in range(M):
   for a in range(2):
    g=0.
    for j in range(M):g+=inv[j,i]*grad[i,j,a]
    for ch in range(2):
     for k in range(8):O[16+ch*8+k]+=g*D[ch,k,s*M+i,a]
 return O
@njit(cache=True,parallel=True)
def sample(seeds, starts, u,c,p, burn,n,thin,step):
 energies=np.empty((len(seeds),n));obs=np.empty((len(seeds),n,49));acc=np.zeros(len(seeds));ends=starts.copy()
 for ch in prange(len(seeds)):
  np.random.seed(seeds[ch]);x=starts[ch].copy();_,l=e.logpsi(x,u,c,p);accepted=0
  for k in range(burn+n*thin):
   z=(x+np.random.normal(0.,step,(N,2)))%1.;_,l1=e.logpsi(z,u,c,p)
   if np.log(np.random.random())<2*(l1-l):x=z;l=l1;accepted+=1
   if k>=burn and (k-burn)%thin==0:
    j=(k-burn)//thin;energies[ch,j]=a.energy(x,u,c,p)[0];obs[ch,j]=derivatives(x,u,c,p)
  acc[ch]=accepted/(burn+n*thin);ends[ch]=x
 return energies,obs,acc,ends

def direction(energies,obs,reg,trust,rate):
 E=energies.ravel();O=obs.reshape(-1,49);O=O-O.mean(0);E=E-E.mean();sd=np.sqrt(np.mean(O*O,0));Z=O/np.maximum(sd,1e-9);S=Z.T@Z/len(Z);f=Z.T@E/len(Z)
 delta=-np.linalg.solve(S+reg*np.eye(49),f)*rate*N
 size=np.sqrt(max(0,delta@S@delta));delta*=min(1.,trust/max(size,1e-15));return delta/np.maximum(sd,1e-9),float(size)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--init',default='confirm.npz');ap.add_argument('--iters',type=int,default=20);ap.add_argument('--chains',type=int,default=24);ap.add_argument('--samples',type=int,default=192);ap.add_argument('--thin',type=int,default=16);ap.add_argument('--seed',type=int,default=198733);ap.add_argument('--reg',type=float,default=.025);ap.add_argument('--trust',type=float,default=.10);ap.add_argument('--rate',type=float,default=25.);ap.add_argument('--out',default='sr');args=ap.parse_args()
 z=np.load(args.init);u,c,p=[z[k].copy() for k in ('uc','ec','p')];rng=np.random.default_rng(args.seed);
 if len(p)==4:p=np.concatenate((p,np.zeros(13)))
 ends=rng.random((args.chains,N,2));step=.009
 if 'ends' in z and len(z['ends'])>=args.chains:ends=z['ends'][:args.chains].copy()
 history=[];start=time.monotonic();best=1.;
 for it in range(args.iters):
  seeds=rng.integers(1,2**31-1,args.chains);t=time.monotonic();E,O,acc,ends=sample(seeds,ends,u,c,p,5000 if it==0 else 800,args.samples,args.thin,step)
  report=e.stats(E);report.update(iter=it,acc=float(acc.mean()),elapsed=time.monotonic()-t,total=time.monotonic()-start);history.append(report);print(json.dumps({k:v for k,v in report.items() if k!='chain_means'}),flush=True)
  np.savez(args.out+f'_{it:03d}.npz',uc=u,ec=c,p=p,ends=ends,energies=E);open(args.out+'.json','w').write(json.dumps(history,indent=2))
  if report['mean']<best:best=report['mean'];np.savez(args.out+'_best.npz',uc=u,ec=c,p=p,ends=ends,energies=E)
  d,size=direction(E,O,args.reg,args.trust,args.rate);print('update',size,'norm',np.linalg.norm(d),flush=True)
  u+=d[:16].reshape(2,8)@UB;c+=d[16:32].reshape(2,8)@EB;p+=d[32:];step*=np.exp(.25*(acc.mean()-.52))
if __name__=='__main__':main()
