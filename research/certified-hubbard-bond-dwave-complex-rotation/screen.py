
import numpy as np,json
from fractions import Fraction as F
from itertools import product
L=8;N=L*L;vs=list(product(range(L),repeat=2));idx={v:i for i,v in enumerate(vs)}
E=[(idx[x,y],idx[(x+1)%L,y]) for x,y in vs]+[(idx[x,y],idx[x,(y+1)%L])for x,y in vs]
groups=[[k for k,e in enumerate(E) if i in e] for i in range(N)]
g=np.array([float(F(s))for s in ["0","-63/256","-124/357","-11961/30464","-773/1904","-11961/30464","-124/357","-63/256","-63/256","-7099/22848","-33587/91392","-9157/22848","-1791/4352","-9157/22848","-33587/91392","-7099/22848","-124/357","-33587/91392","-4519/11424","-5429/13056","-151/357","-5429/13056","-4519/11424","-33587/91392","-11961/30464","-9157/22848","-5429/13056","-9787/22848","-13193/30464","-9787/22848","-5429/13056","-9157/22848","-773/1904","-1791/4352","-151/357","-13193/30464","-52/119","-13193/30464","-151/357","-1791/4352","-11961/30464","-9157/22848","-5429/13056","-9787/22848","-13193/30464","-9787/22848","-5429/13056","-9157/22848","-124/357","-33587/91392","-4519/11424","-5429/13056","-151/357","-5429/13056","-4519/11424","-33587/91392","-63/256","-7099/22848","-33587/91392","-9157/22848","-1791/4352","-9157/22848","-33587/91392","-7099/22848"]])
A=np.array([[g[idx[(a-x)%L,(b-y)%L]]for x,y in vs]for a,b in vs])
ea,eb=np.array(E).T;gi=np.array(groups)
ref=E[0]
# bond stabilizer x->1-x and y->-y
def orbit(e):
 return min(tuple(sorted(idx[((1-x if a else x)%L,(-y if b else y)%L)]for x,y in [vs[i]for i in e]))for a,b in product(range(2),repeat=2))
o={orbit(e) for e in E}; print('orbits',len(o))
ts=[.5,1,2,4,8,16,32]
qs=np.arange(0,12.001,0.025)
picks={}
for e in sorted(o):
 b=np.zeros(N)
 for i in ref:b[i]+=1
 for i in e:b[i]-=1
 phi=A@b;R=b@phi;d=phi[ea]-phi[eb]
 w=np.cosh(qs[:,None]*d[None,:])-1
 st=np.sqrt((w[:,gi]**2).sum(axis=2))
 side=(np.array([sum(v)%2 for v in vs])==0)
 n=np.minimum(st[:,side].sum(axis=1),st[:,~side].sum(axis=1))
 ne=w.sum(axis=1)
 for T in ts:
  a=-qs*R+2*n/T; z=-qs*R+2*ne/T
  i,j=np.argmin(a),np.argmin(z)
  picks.setdefault(str(T),[]).append([list(e),sum(orbit(f)==e for f in E),int(i),int(j),float(np.exp(a[i])),float(np.exp(z[j]))])
for T in ts:
 a=picks[str(T)]
 print(T,sum(r[1]*r[4]for r in a)/128, sum(r[1]*r[5]for r in a)/128)
print("JSON="+json.dumps(picks))
