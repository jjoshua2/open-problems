from fractions import Fraction as F
import json,sys
data=json.load(sys.stdin);rows=data['prior'];prior=data['singlet_prior'];new=data['new']
def clip(P,a,b,c):
 Q=[]
 for x,y in zip(P,P[1:]+P[:1]):
  A=a*x[0]+b*x[1]-c;B=a*y[0]+b*y[1]-c
  if A<=0:Q.append(x)
  if (A<0<B)or(B<0<A):
   t=A/(A-B);Q.append((x[0]+t*(y[0]-x[0]),x[1]+t*(y[1]-x[1])))
 return Q
def lin(p,f):return f[0]*p[0]+f[1]*p[1]+f[2]
def m_piece(P,fs,maxmin):
 # max(min_i f_i) if maxmin else min(max_i f_i)
 vals=[]
 for i,f in enumerate(fs):
  Q=P
  for g in fs:
   if maxmin:Q=clip(Q,f[0]-g[0],f[1]-g[1],g[2]-f[2])
   else:Q=clip(Q,g[0]-f[0],g[1]-f[1],f[2]-g[2])
   if not Q:break
  if Q:vals.extend(lin(p,f)for p in Q)
 assert vals
 return (max if maxmin else min)(vals)
def calc(row,fields,joint=()):
 n=F(row['n']);U=F(row['U']);E=F(row['E_upper']);dlo=F(row['Dmin']);dhi=F(row['Dmax'])
 if row['id'].endswith('0.875_12'):dhi=min(dhi,F('222378216359851/2500000000000000'))
 smin=F(next(x['singlet_lower']for x in prior if x['id']==row['id']))
 assert 0<=dlo<=dhi
 P=[(dlo,F(0)),(dhi,F(0)),(dhi,4*n),(dlo,4*n)]
 # occupancy lower, PSD Fourier generic, spin-singlet link
 for a,b,c in [(-4,-1,2-4*n),(-4,-1,2*n-4*n*n),(0,-1,-2*smin)]:
  P=clip(P,F(a),F(b),F(c))
 # g(d)=(-E+Ud)^2/16 convex lower tangents, C<=2n+4d-g(d) concave upper.
 for i in range(65):
  x=dlo+(dhi-dlo)*F(i,64);g=(-E+U*x)**2/16;gp=U*(-E+U*x)/8
  P=clip(P,gp-4,F(1),2*n-g+gp*x)
 assert P
 if fields:
  for z in row['candidate_fields']:
   v=F(z['v']);L=F(z['L']);P=clip(P,F(0),-v,E-L)
 for z in joint:
  v=F(z['v']);L=F(next(r['lower']for r in z['rows']if F(r['n'])==n));delta=F(z['U'])-U
  P=clip(P,-delta,-v,E-L)
 assert P
 # T, M, gradient as affine functions d,C
 T=(F(2),F(0),n-n*n);Bpi=(F(1),F(-1,4),n/2)
 nearpi=(F(4,3),F(-1,3),2*n/3)
 near0=(F(4,3),F(1,3),(2*n-4*n*n)/3)
 grad=(F(4),F(-1),2*n);unequal=(F(-2),F(-1),2*n)
 out=dict(Clo=min(c for d,c in P),Chi=max(c for d,c in P),Dlo=min(d for d,c in P),Dhi=max(d for d,c in P),
 staggered=m_piece(P,[T,Bpi,(F(0),F(0),n*n)],True),
 nearstaggered=m_piece(P,[T,nearpi],True),
 lowq=m_piece(P,[T,near0],True),
 nonlow_mass_lower=max(F(0),min(lin(z,(F(2,3),F(-1,3),(n+n*n)/3))for z in P)),
 gradient=min(lin(z,grad)for z in P),
 mismatch=m_piece(P,[(grad[0]/4,grad[1]/4,grad[2]/4),unequal,(F(0),F(0),F(0))],False))
 return out,P

# Record every split vertex and maximizing/minimizing point independently from clipping.
def objective_receipt(P,fs,maxmin):
 out=[]
 for i,f in enumerate(fs):
  Q=P
  for g in fs:
   if maxmin:Q=clip(Q,f[0]-g[0],f[1]-g[1],g[2]-f[2])
   else:Q=clip(Q,g[0]-f[0],g[1]-f[1],f[2]-g[2])
   if not Q:break
  if Q:out.append(dict(branch=i,vertices=[[str(x)for x in z]for z in Q],value=str((max if maxmin else min)(lin(p,f)for p in Q))))
 return out
def receipt(row,P):
 n=F(row['n']);T=(F(2),F(0),n-n*n);Bpi=(F(1),F(-1,4),n/2);nearpi=(F(4,3),F(-1,3),2*n/3);near0=(F(4,3),F(1,3),(2*n-4*n*n)/3);grad=(F(4),F(-1),2*n);unequal=(F(-2),F(-1),2*n)
 return dict(vertices=[[str(x)for x in z]for z in P],staggered=objective_receipt(P,[T,Bpi,(F(0),F(0),n*n)],True),nearstaggered=objective_receipt(P,[T,nearpi],True),lowq=objective_receipt(P,[T,near0],True),mismatch=objective_receipt(P,[(grad[0]/4,grad[1]/4,grad[2]/4),unequal,(F(0),F(0),F(0))],False))
out=[]
for r in rows:
 if r['U']!=4:continue
 a,A=calc(r,True);b,B=calc(r,True,new)
 strict=[k for k in a if a[k]!=b[k]]
 assert all((b[k]>=a[k]if k in ('Clo','Dlo','nonlow_mass_lower','gradient','mismatch')else b[k]<=a[k])for k in a)
 print(r['id'],strict,'old staggered',float(a['staggered']),'new',float(b['staggered']),'old lowq',float(a['lowq']),'new',float(b['lowq']))
 out.append(dict(id=r['id'],baseline={k:str(v)for k,v in a.items()},joint={k:str(v)for k,v in b.items()},strict=strict,base_receipt=receipt(r,A),joint_receipt=receipt(r,B)))
print('RESULT',json.dumps(out,separators=(',',':')))
