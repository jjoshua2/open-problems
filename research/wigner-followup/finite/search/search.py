import numpy as np,json,sys
from scipy.special import erfc
from scipy.optimize import linprog
from pathlib import Path
import tarfile
rs=int(sys.argv[1])
src=Path(__file__).resolve().parents[3]/"certified-heg2d-zpf-strict-transfer45/qmbl_zpf_strict2d_transfer45.tar.gz"
with tarfile.open(src) as f:
 w=json.load(f.extractfile(f"qmbl_zpf_strict2d_transfer45/rs{rs}.json"))
eps,tau,pw,eta,mu=map(w.get,['eps','tau','pw','eta','mu'])
if sys.argv[2] != 'default':eps=float(sys.argv[2])
c=np.geomspace(.18,5.5,17);d=np.array([.205,.22,.24,.26,.28,.30,.32,.35,.4,.46,.55,.62,.7,.81]); a=np.geomspace(.235,7.5,17)
b=np.array(w['b']);o=np.array(w['o'])
n,m,k=len(a),len(c),len(d)
pi=np.pi
r=np.linspace(.03,14,18000)
q=np.linspace(.004,45,16000)
u=(r/tau)**pw;A=(1-eta)*np.exp(-u);B=eta*np.exp(-mu*r*r);Kb=A+B;g=1/np.sqrt(1+Kb);phi=Kb/(np.sqrt(1+Kb)*(1+np.sqrt(1+Kb)));curv=eps*eps/4*(np.maximum(A*pw*pw*(u*u-u)/r**2,0)+np.maximum(B*(4*mu*mu*r*r-4*mu),0))/(1+Kb)
ph4=phi/(1+np.sqrt(g)); loss=eps/pi*(2*ph4[:,None]-phi[:,None]*d[None,:])
Lr=4*c**2/pi*(1-r[:,None]**2*c)*np.exp(-r[:,None]**2*c)
Tr=d/pi*np.exp(-r[:,None]**2*d)
Dr=erfc(r[:,None]*np.sqrt(a))/r[:,None]
E=erfc(q[:,None]/(2*np.sqrt(a)))
W=np.exp(-q[:,None]**2/(4*b))@o
J=np.exp(-q[:,None]**2/(4*c))*q[:,None]**1.5/(np.sqrt(2*pi)*W[:,None])
J/=np.sqrt(E[:,-1:]);E/=E[:,-1:]
theta=(1+2*np.exp(-d*pi*26)/(1-np.exp(-d*pi*26)))
obj=np.r_[(np.sqrt(a)+1/np.sqrt(a))/np.sqrt(pi), np.zeros(m),-eps/(2*pi)*(1-d*theta**2)]
margin=.0006
Ar=np.vstack([np.c_[-Dr*(1-margin),np.zeros_like(Lr),loss],np.c_[-Dr*(1-margin),eps*g[:,None]*Lr,loss+eps*g[:,None]*Tr]])
br=-np.tile(curv+2e-7*np.exp(-.6*r*r),2)
den=np.max(abs(Ar),axis=1)
Ar/=den[:,None];br/=den
bound=[(.005,20)]+[(-35,35)]*(n-2)+[(.04,30)]+[(.15,20)]+[(-45,45)]*(m-1)+[(0,20)]*k
eq=np.r_[np.ones(n),np.zeros(m+k)]
J*=1.001
ii=np.unique(np.r_[np.arange(0,2*len(r),100),2*len(r)-1])
jj=np.unique(np.r_[np.arange(0,len(q),95),len(q)-1])
def tang(jj,z):
 return np.c_[-E[jj],2*z[:,None]*J[jj],np.zeros((len(jj),k))],z*z
Am,bm=tang(jj,np.zeros(len(jj)))
for z in (-1,1,3):
 temp,x=tang(jj,np.full(len(jj),z));Am=np.vstack([Am,temp]);bm=np.r_[bm,x]
def peaks(x):
 return np.where((x>=np.roll(x,1))&(x>=np.roll(x,-1))&(x>1.e-10))[0]
for it in range(45):
 res=linprog(obj,A_ub=np.vstack([Ar[ii],Am]),b_ub=np.r_[br[ii],bm],A_eq=[eq],b_eq=[1.],bounds=bound,method='highs', options={'primal_feasibility_tolerance':1.e-9,'dual_feasibility_tolerance':1.e-9})
 if not res.success:print(res.message);break
 p,l,t=np.split(res.x,[n,n+m]); z=J@l; v=E@p
 dr=Ar@res.x-br;dq=z*z-v
 print(rs,it,-res.fun/rs, 'err',dr.max(),dq.max(), 'mins', min(v),min(Dr@p/Dr[:,0]),flush=True)
 if dr.max()<3e-9 and dq.max()<2e-8:break
 ii=np.unique(np.r_[ii,peaks(dr)])
 j=peaks(dq)
 at,bt=tang(j,z[j])
 Am=np.vstack([Am,at]);bm=np.r_[bm,bt]
for key,val in zip('apcldt',(a,p,c,l,d,t)):w[key]=np.round(val,12).tolist()
w['eps']=eps
for key in ('cl','G','J'):w.pop(key,None)
json.dump(w,open(sys.argv[3],'w'),indent=2)
