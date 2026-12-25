"""Exact rational multi-factor positive Coulomb variance certificate.
All input model transformations are directed intervals; every rank coupling,
Gram norm, spectral endpoint, gap allocation and final gain is rational.
"""
from exact_variance import *
def check_multi(name):
 S,H,C,En=matrix_load(name);a=np.load('witness_refined.npz');h,g,eh,ew,X=transform(S,H,C,a['X'])
 z=np.load('multi_rank_witness.npz');den=fracarr(a['D']);n=len(h);v=fracarr(z['v']);Y=fracarr(z['Y']);ss=fracarr(z['s'])
 weights=[F(int(v),10**10)for v in z['weights']]
 assert all(q>0 for q in weights) and sum(weights)<=1 and len(weights)==len(ss)
 assert all(v[i]<=v[i+1] for i in range(n-1))
 p=np.array(list(itertools.combinations_with_replacement(range(n),2)));i,j=p.T
 cf=g[i[:,None],j[:,None],i[None,:],j[None,:]]
 cc,detail=psd_endpoint(I(cf),eigvalsh(cf,subset_by_index=[0,0])[0]/2);assert cc>0
 c=fracarr(cf);W=c@ss.T;gram=ss@W;ds=[gram[k,k]for k in range(len(ss))];assert min(ds)>0
 # Exact upper Gershgorin of normalized c-Gram. Then C >= sum (Cs_i)(Cs_i)^T/(kappa*d_i).
 kappa=1+max(sum(abs(gram[i,j])/exactsqrtfloor(ds[i]*ds[j])for j in range(len(ss))if i!=j)for i in range(len(ss)))
 idx=np.zeros((n,n),int)
 for k,(i,j) in enumerate(p):idx[i,j]=idx[j,i]=k
 Dp=np.array([den[i,j]*(1 if i==j else 2)for i,j in p],dtype=object);Jp=c@Dp;J=Jp[idx];K=np.empty((n,n),dtype=object)
 for i in range(n):
  for j in range(n):K[i,j]=sum(c[idx[i,r],idx[r,j]]for r in range(n))
 A=fracarr(h)+J-K/2;C0=-sum(Dp*Jp)/2
 M=Y.T@Y;e=exact_norm(M-np.eye(n,dtype=int));assert e<F(1,1000000)
 d0=e/(1-e);fac=2*d0+d0*d0;U0=Y.T@A@Y;errA=exact_norm(U0-np.diag(v))+fac*exact_norm(U0)
 gap=v[5]-v[4];assert gap>0
 gains=[];details=[];i,j=p.T
 for k,frac in enumerate(weights):
  L=np.empty((n,n),dtype=object);L[i,j]=L[j,i]=W[:,k];B0=Y.T@L@Y;errL=fac*exact_norm(B0)
  shift=sum(den[i,j]*L[i,j]for i in range(n)for j in range(n));tr=2*sum(B0[i,i]for i in range(5))-shift
  r0sq=tr*tr+2*sum(B0[i,j]**2 for i in range(5,n)for j in range(5));r=max(F(0),exactsqrtfloor(r0sq)-10*errL)
  IL=to_interval(L);_,x=spectral(IL,I(np.eye(n)),5);_,y=spectral(-IL,I(np.eye(n)),5)
  lo=2*F(x['exact_sum'])-shift;hi=-2*F(y['exact_sum'])-shift;m=max(abs(lo),abs(hi))
  Delta=gap*frac;gain=Delta*r*r/(2*Delta*kappa*ds[k]+m*m+r*r);gains.append(gain)
  details.append(dict(weight=str(frac),d=str(ds[k]),r=str(r),m=str(m),gain=str(gain),gain_float=float(gain)))
 total=F(float(En.l))+C0+2*sum(v[:5])-10*errA+sum(gains)-10*F(eh)-45*F(ew);q=F((total*1000000).__floor__(),1000000)
 print(name,'exact multi endpoint',q,'gains',[float(x)for x in gains],'total gain',float(sum(gains)),'kappa',float(kappa),flush=True)
 return dict(matrix=name,lower_exact=str(q),lower_total=float(total),gain=float(sum(gains)),kappa=str(kappa),num_factors=len(weights),details=details,Coulomb_PSD_exact=str(cc))
if __name__=='__main__':
 r=[check_multi(x)for x in ['integrals.npz','integrals_alt.npz']]
 json.dump(r,open('multi_rank_exact.json','w'),indent=2)
