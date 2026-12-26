# Exact lithium spin-resolved close-pair event certificate. Python stdlib.
import json,hashlib,sys
from pathlib import Path
from fractions import Fraction as F
from math import factorial as fac
def prod(a,b):
 d={}
 for x,c in a.items():
  for y,w in b.items():d[x+y]=d.get(x+y,F(0))+c*w
 return d
def mom(e,k):return F(fac(k),1)/e**(k+1)
def integ(a,k):return sum(c*mom(e,k) for e,c in a.items())
def dot(a,b,k=2):return integ(prod(a,b),k)
def one(a,b):return dot({e:-e*c for e,c in a.items()},{e:-e*c for e,c in b.items()})/2-3*dot(a,b,1)
def ordered(a,b): # inner x, outer y
 return sum(c*w*(F(2,x**3)* (mom(y,1)-mom(x+y,1)-x*mom(x+y,2)-x*x/2*mom(x+y,3))) for x,c in a.items() for y,w in b.items())
def coul(a,b):return ordered(a,b)+ordered(b,a)
def trial(a,b):
 u={a:F(1)};v={b:F(1),a:-mom(a+b,2)/mom(2*a,2)};su=dot(u,u);sv=dot(v,v);U=prod(u,u);V=prod(v,v);W=prod(u,v)
 return 2*one(u,u)/su+one(v,v)/sv+coul(U,U)/su**2+(2*coul(U,V)-coul(W,W))/(su*sv)

# Exact trial from fixed rational grid. Common angular factors cancel.
a,b=F(53,20),F(7,20); U=trial(a,b)
L=F(-2003099422961,250000000000); Es=F(-496061217,156250000); Eo=(L-Es)/2
Cs=F(2718,1000)*F(87,250); Co=F(2718,1000)*F(27,100)
Qo=F(29,25)
Ew=F(-120257,100000)+F(-5586,3125)-Co*Qo**2/2
Bs=-F(63,100)*F(9,2)*F(5,4)
Bo=-F(9,2)*(F(37,100)+F(1,2))
As=F(63,100)*F(9,4); Ao=(F(37,100)+F(1,2))/8
assert U>L and Es>Bs and Eo>Ew>Bo
def ceil(q,n=12):return F(-((-q.numerator*10**n)//q.denominator),10**n)
def calc_s(r,eps):
 f=Es+eps/(1-eps)*Bs
 g=eps*As/r**2+max(F(0),1/r-Cs)
 return f,g
def calc_o(r,eps,th):
 f=(1-th)*Eo/(1-eps)+th*(Ew+eps/(1-eps)*Bo)
 g=eps*Ao/r**2+th*max(F(0),1/r-Co)
 return f,g
def cap(n,d,maximum=F(1)):return min(maximum,n/d) if d>0 else maximum
def bestpair(num,den):return cap(num,den)

def gitsha(raw):return hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
def verify(craw,sraw):
 C=json.loads(craw); source=json.loads(sraw)
 assert gitsha(sraw)==C['source_sha']=='4278cc8deebf82cfbdc8415c3415318c885e08eb'
 assert source['instance_id']==C['id']=='Atom/Li_q0_s1_none'
 assert source['params']=={'element':'Li','Z':3,'charge':0,'N_up':2,'N_dn':1,'basis':'none'}
 assert C['a']=='63/100' and F(C['same'])==Es and F(C['lower_total'])==L
 assert F(C['opposite_lower'])>=Eo
 S,P,D=C['slots']
 assert S['alpha']=='63/100' and S['params']==['87/250','32/25']
 assert P['alpha']=='37/100' and D['alpha']=='1/2' and P['params']==D['params']==['27/100','29/25']
 assert F(P['l0'])+F(D['l0'])-Co*Qo**2/2==Ew
 assert F(S['l0'])+min(F(S['l0_second']),F(S['l1']))-Cs*F(32,25)**2/2==Es
 assert (U,53,7)==min((trial(F(i,20),F(j,20)),i,j) for i in range(45,71) for j in range(5,31))
 rows=[]
 for r in map(F,['.025','.05','.075','.1','.15','.2','.25','.3','.5','.75','1']):
  ss=[(f,g,F(i,40)) for i in range(37) for f,g in [calc_s(r,F(i,40))]]
  oo=[(f,g,F(i,40),F(j,40)) for i in range(37) for j in range(41) for f,g in [calc_o(r,F(i,40),F(j,40))]]
  sr=cap(U-L, max(F(0),1/r-Cs))
  s=min((cap(U-f-2*Eo,g),eps) for f,g,eps in ss)
  o0=cap(U-Es-2*Ew,2*max(F(0),1/r-Co))
  o=min((cap(U-Es-2*f,2*g),eps,th) for f,g,eps,th in oo)
  j=min((cap(U-fs-2*fo,min(gs,go)),es,eo,th) for fs,gs,es in ss[::4] for fo,go,eo,th in oo if eo.denominator<=10 and th.denominator<=10)
  j0=min(F(1),sr+2*o0); junion=min(F(1),s[0]+2*o[0]); jc=min(j[0],junion)
  item={'r':r,'same_residual':sr,'same_best':s[0],'same_eps':s[1],'opp_residual_per_label':o0,'opp_best_per_label':o[0],'opp_eps':o[1],'opp_theta':o[2],'any_residual_union':j0,'any_improved_union':junion,'any_joint':j[0],'any_best':jc,'joint_eps_same':j[1],'joint_eps_opp':j[2],'joint_theta_opp':j[3]}
  rec={k:str(v) for k,v in item.items()}
  rec.update({k+'_ceil12':str(ceil(v)) for k,v in item.items() if k not in ['r','same_eps','opp_eps','opp_theta','joint_eps_same','joint_eps_opp','joint_theta_opp']})
  rows.append(rec)
 return {'id':C['id'],'source_sha':C['source_sha'],'U':str(U),'U_ceil12':str(ceil(U)),'L':str(L),'Es':str(Es),'Eo':str(Eo),'Ew':str(Ew),'Cs':str(Cs),'Co':str(Co),'Bs':str(Bs),'Bo':str(Bo),'same_hardy':str(As),'opp_hardy':str(Ao),'rows':rows}
if __name__=='__main__':
 print(json.dumps(verify(Path(sys.argv[1] if len(sys.argv)>1 else 'certificate.json').read_bytes(),Path(sys.argv[2] if len(sys.argv)>2 else 'Li_q0_s1_none.json').read_bytes()),indent=2,sort_keys=True))
