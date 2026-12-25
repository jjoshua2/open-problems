from fractions import Fraction as F
from math import isqrt
import json
D=10**12
def floor(x,d=D):return F(x.numerator*d//x.denominator,d)
def ceil(x,d=D):return -floor(-x,d)
def sqrtlo(x,d=D):
 assert x>=0
 v=F(isqrt(x.numerator*d*d//x.denominator),d)
 assert v*v<=x<(v+F(1,d))**2
 return v
def cbrtlo(x,d=D):
 assert x>=0
 target=x.numerator*d**3//x.denominator
 lo=0;hi=1
 while hi**3<=target:hi*=2
 while hi-lo>1:
  m=(hi+lo)//2
  if m**3<=target:lo=m
  else:hi=m
 v=F(lo,d);assert v**3<=x<(v+F(1,d))**3
 return v
def atan_small(x):
 assert 0<=x<=F(1,2)
 z=sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(80)),F(0))
 return z,z+x**161/161
def atan(x):
 if x<=F(1,2):return atan_small(x)
 a,b=atan_small(F(1,5));c,d=atan_small(F(1,239));p0,p1=4*a-d,4*b-c # pi/4
 a,b=atan_small((1-x)/(1+x))
 return p0-b,p1-a
def ell(t):
 if t==0:return F(2),F(2),F(2,3),F(2,3),F(2,3),F(2,3)
 c=(1-t*t)/(1+t*t);e=2*t/(1+t*t)
 al,ah=atan(t);J0l,J0h=4*al/e,4*ah/e
 Xl,Xh=(J0l/2-c)/(e*e),(J0h/2-c)/(e*e)
 Zl,Zh=(2/c-J0h)/(e*e),(2/c-J0l)/(e*e)
 assert Xl>0 and Zl>0 and 2*Xl+c*c*Zl<=J0h and 2*Xh+c*c*Zh>=J0l
 return J0l,J0h,Xl,Xh,Zl,Zh
def shell(n):
 q=1;S=0
 while n>0:
  d=min(n,q);S+=d*q;n-=d;q+=1
 return S
def ffloat(x):return F(str(x))
def exact_grid(v):return floor(ffloat(v))
def cert_ell(n,w,e0,q,t,sg):
 J0l,_,Xl,Xh,Zl,Zh=ell(t)
 R=cbrtlo(F(3*n,2)*Xh/(q*w*w))+F(1,D)
 assert q*w*w/2>=F(3*n,4)*Xh/R**3
 s=sg
 assert s>0
 osc=w+(e0-1)*w*sqrtlo(1-q)
 out=osc+F(9*n*n,20)*J0l/R-F(3*n*n,20)*s*s*(2*Xh+Zh)/R**3-F(3*n,5)/s
 return out,dict(q=str(q),t=str(t),R=str(R),s=str(s),J0_low=str(floor(J0l)),X_high=str(ceil(Xh)),Z_high=str(ceil(Zh)))
def cert_pair(n,w,e0,S,O,z):
 k,v,f0,f1=[exact_grid(a) for a in z]
 assert 0<=k<1 and 0<=v<1
 K=F(2,n)*(1-k);V=w*w*(1-v)/(2*n)
 a=sqrtlo(V/K)
 assert V>=K*a*a
 def per(m,f):
  b=floor(f/(K*(2*m+1)))
  assert b>=0 and 1-K*b*(2*m+1)>=0
  q=2*K*a*b;c=1-K*b*(2*m+1)
  return 2*K*a*(m+1)-K*b*b+2*sqrtlo(q*c),b
 p0,b0=per(0,f0);p1,b1=per(1,f1)
 out=w+(e0-1)*w*sqrtlo(k*v)+O*p0+S*p1
 return out,dict(k=str(k),v=str(v),a=str(a),b0=str(b0),b1=str(b1))
def classical(n,w,e0,q):
 return w+(e0-1)*w*sqrtlo(1-q)+F(n*(n-1),2)*F(3,2)*cbrtlo(q*w*w/n)
def main():
 rows=[json.loads(x) for x in open('metadata.jsonl')]
 screen=json.load(open('screen.json')); es=json.load(open('ellipsoid.json'))
 results=[]
 for x,y,z in zip(rows,screen,es):
  assert x['id']==y['id']==z['id']
  n=x['n_sites'];p=x['params'];up=p['N_up'];dn=p['N_dn'];assert up+dn==n and x['boundary']=='O' and x['lattice']=='harmonic'
  S=up*(up-1)//2+dn*(dn-1)//2;O=up*dn;assert S+O==n*(n-1)//2
  # outward decimal frequency strictly below reported decimal, also below exact intended rational represented there.
  w=floor(ffloat(p['omega']),10**10)-F(1,10**10);assert w>0
  e0=shell(up)+shell(dn)
  q=exact_grid(y['classical_q'])
  C=classical(n,w,e0,q)
  qball=exact_grid(y['ball_q'])
  sball=cbrtlo(1/(qball*w*w))
  B,bmeta=cert_ell(n,w,e0,qball,F(0),sball)
  E,emeta=cert_ell(n,w,e0,exact_grid(z['q']),F(str(z['t'])),exact_grid(z['s']))
  P,pmeta=cert_pair(n,w,e0,S,O,y['pair_x'])
  cand={'free':w*e0,'classical':C,'sphere':B,'ellipsoid':E,'pair':P}
  key=max(cand,key=cand.get);best=floor(cand[key],10**6)
  rowsE=[r['energy'] for r in x['rows'] if r['energy'] is not None]
  rec=dict(id=x['id'],sha=x['sha'],n=n,up=up,dn=dn,w=str(w),shell_sum=e0,
   qclassical=str(q),sphere=bmeta,ellipsoid=emeta,pair=pmeta,
   endpoints={k:str(floor(v,10**9)) for k,v in cand.items()},best_key=key,lower=str(best),listed_min=min(rowsE))
  assert float(best)<min(rowsE)+1e-5,(rec,rowsE)
  results.append(rec)
 json.dump(results,open('certified.json','w'),indent=2)
if __name__=='__main__':main()
