from exact import *
import json
x=json.load(open('rows.json'));Z=list(map(F,x['Z']));Q=list(map(F,x['Q']));C=list(map(F,x['C']));h=F(x['h']);M=x['M'];B=12+9*h
s={'extra_points':[],'extra_covers':[],'finite_caps':[]}
for t,c in [(F('1.86'),None),(F('1.87'),999),(F('1.88'),995),(F('1.89'),990)]:
 b=1/t;v=b*B;e=F(3)**ceil(v);rz=e*v**(M+1)/factorial(M+1);rq=12*b*e*v**M/factorial(M)
 a,u=interval(Z,Q,rz,rq,b);s['extra_points'].append({'T':str(t),'q':[str(a),str(u)],'Rz':str(rz),'Rq':str(rq)})
 if c is None:assert a>1;print('exact lower nonwin',t,float(a));continue
 leaves=certify(Z,Q,rz,rq,F(0),b,c)
 s['extra_covers'].append({'Tmin':str(t),'qU':str(F(c,1000)),'leaves':leaves})
 print('exact extra cover',t,c,len(leaves))
for p in x['points']:
 q=outward(F(p['q'][1]));ell=outward(F(p['ell'][1]));assert q<1
 for L in [8,16]:
  # periodic separations relative to one site, no assumption of independent sites.
  cap=sum(q**(max(min(a,L-a),min(b,L-b))//2)for a in range(L)for b in range(L))/L**2
  s['finite_caps'].append({'L':L,'T':p['T'],'qU':str(q),'ellU':str(ell),'chiU':str(outward(ell/(1-q))),'m2U':str(outward(cap))})
  print('finite',L,p['T'],'chiU',float(outward(ell/(1-q))),'m2U',float(outward(cap)))
json.dump(s,open('transfer.json','w'),sort_keys=True)
