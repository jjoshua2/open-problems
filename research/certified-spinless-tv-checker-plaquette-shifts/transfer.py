from fractions import Fraction as F
import json,sys,itertools as it,hashlib
d=json.load(sys.stdin);L={};U={}
for m in d['metadata']:
 b=m['raw'].encode();assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==m['sha']
 z=json.loads(b);V=m['V'];ID=z['instance_id'];assert z['model']=='tV' and z['lattice']=='square' and z['boundary']=='P' and z['n_sites']==64 and z['params']=={'Nf':32,'V':V}
 row=next(x for x in d['lower_csv']if x.startswith(ID+','));L[V]=F(row.split(',')[1])
 row=next(x for x in d['upper_rows']if x.startswith('| '+ID+' |'));U[V]=F(row.split('|')[2].strip().split('=')[0].strip().replace('−','-'))
K0=F(-791053391,10**9);L[0]=K0
def clip(P,a,b,c):
 Q=[]
 for x,y in zip(P,P[1:]+P[:1]):
  A=a*x[0]+b*x[1]-c;B=a*y[0]+b*y[1]-c
  if A<=0:Q.append(x)
  if(A<0<B)or(B<0<A):
   t=A/(A-B);Q.append(tuple(xi+t*(yi-xi)for xi,yi in zip(x,y)))
 return list(dict.fromkeys(Q))
# lower bound q=Pr(nonchecker) from local kinetic norm:
# -E+(V/2-1)q <= 2 sqrt(q). On [0,1] function 2sqrt(q)-(V/2-1)q increasing for V<=4.
def qbase(V,E):
 lo,hi=F(0),F(1);a=F(V,2)-1
 for _ in range(45):
  q=(lo+hi)/2;r=-E+a*q
  if r>=0 and r*r>4*q:lo=q
  else:hi=q
 assert lo>=0 and -E+a*lo>=0 and (-E+a*lo)**2>4*lo
 return lo
def extrema(P,V,E,L0):
 assert P;cL=min(x for x,y in P);cU=max(x for x,y in P);pL=min(y for x,y in P);pU=max(y for x,y in P)
 neg=max(F(0),-E/4+F(V-2,4)*(cL if V>=2 else cU))
 return dict(Clo=cL,Chi=cU,checker_lo=pL,checker_hi=pU,nonchecker_lo=1-pU,uniform_lo=max(F(0),min(y+2*x-1 for x,y in P)),uniform_hi=min(F(1),max(y+2*x-1 for x,y in P)),negativity_lo=neg,kinetic_magnitude_lo=-E+V*cL)
out=[]
for V in (1,2,4):
 E=U[V];q0=qbase(V,E)
 cmin=max([F(0),q0/2]+[(ll-E)/(v-V)for v,ll in L.items()if v>V])
 cmax=min([F(1,2)]+[(E-ll)/(V-v)for v,ll in L.items()if v<V])
 P=[(cmin,F(0)),(cmax,F(0)),(cmax,1-q0),(cmin,1-q0)]
 P=clip(P,F(-2),F(-1),F(-1));P=clip(P,F(1),F(1),F(1))
 old=extrema(P,V,E,L[V]);new=P;planes=[]
 for r in d['new']:
  assert r['minimum_margin']>0;v=F(r['V']);w=F(r['W']);l=F(r['site_lower'])
  # (v-V) C + w P >= l-E
  hp=(V-v,-w,E-l);planes.append(hp);new=clip(new,*hp)
 e=extrema(new,V,E,L[V]);gains=[k for k in e if e[k]!=old[k]]
 assert all(e[k]>=old[k] if k.endswith('_lo') or k=='Clo' else e[k]<=old[k] for k in e)
 print('V',V,'prior',{k:float(v)for k,v in old.items()},'new',{k:float(v)for k,v in e.items()},'gains',gains)
 out.append(dict(V=V,E_upper=str(E),L_exact=str(L[V]),old={k:str(v)for k,v in old.items()},new={k:str(v)for k,v in e.items()},gains=gains,qbase=str(q0),halfplanes=[[str(v)for v in hp]for hp in planes],prior_vertices=[[str(x),str(y)]for x,y in P],new_vertices=[[str(x),str(y)]for x,y in new]))
print('FINAL',json.dumps(out))
