from fractions import Fraction as F
from pathlib import Path
import json, hashlib, math, importlib.util
r=Path.cwd();src=r.parent/'ecepp_be_fixture_author'
def blob(f):
 b=f.read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
pins={'be-on-archived.json':None,'be-off-archived.json':'bb3bec982dd82d9efbabaeb023850f62017f342e','pr42-ecp.py':'e74c0fec56e12ad0c0bfb2ddf0767e4325080b10','tables.json':'dcabde2d49f85afbf92bbe93aa581aaf203ea880'}
actual={k:blob(src/k) for k in pins}
for k,x in pins.items():
 if x is not None:assert actual[k]==x,(k,actual[k])
on=json.loads((src/'be-on-archived.json').read_text());off=json.loads((src/'be-off-archived.json').read_text())
assert on['params']['variant']!=off['params']['variant'];assert {k:v for k,v in on['params'].items() if k!='variant'}=={k:v for k,v in off['params'].items() if k!='variant'}
assert on['n_electrons']==off['n_electrons']==2
table=json.loads((src/'tables.json').read_text())
t=table['ecepp']['Be'];alpha,w=t['polarization'];assert F(str(alpha))==F(13,250) and F(str(w))==F(128279,200000)
# Independent alternate series: alternating Taylor partial sums S_80 and S_81
# bracket exp(-x) for x=1 and 4; subsequent terms decrease in absolute size.
def expneg(x):
 x=F(x);term=F(1);s=term
 for n in range(1,81):
  term*=(-x)/n;s+=term
 n81=term*(-x)/81
 assert n81<0 and x<82
 return s+n81,s
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def scale(a,x):return tuple(sorted((a[0]*x,a[1]*x)))
def mul(a,b):
 p=[x*y for x in a for y in b];return min(p),max(p)
def neg(a):return (-a[1],-a[0])
def sq(a):
 assert a[0]>=0
 return a[0]**2,a[1]**2
def A(x,r):
 ex=expneg(x);f=(1-ex[1],1-ex[0]);return scale(sq(f),1/(r*r))
rows=[]
for name,a,v in [('decimal',F(13,250),F(128279,200000)),('binary64',F.from_float(alpha),F.from_float(w))]:
 p,q=A(1,v),A(4,2*v);base=scale(add(sq(p),sq(q)),-a/2)
 for sw in [False,True]:
  for ang in [1,0,-1]:
   # swapping coordinates does not alter the CPP field square or pair term
   delta=scale(mul(p,q),-a*ang);full=add(base,delta)
   assert base[1]-base[0]<F(1,10**12) and full[1]-full[0]<F(1,10**12)
   if ang: assert min(abs(delta[0]),abs(delta[1]))>F(1,10**8) and (delta[1]<0 if ang==1 else delta[0]>0)
   else: assert delta==(0,0) and full==base
   rows.append(dict(params=name,swap=sw,cos=ang,one_body=list(map(str,base)),full=list(map(str,full)),difference=list(map(str,delta)),no_cpp=['0','0']))
out={'scope':'analytic only, not actual parser/runtime or energy', 'pins':actual,'rows':rows,'jax_present':bool(importlib.util.find_spec('jax')),'jaxlib_present':bool(importlib.util.find_spec('jaxlib'))}
Path('independent.json').write_text(json.dumps(out,indent=2)+'\n')
print('Alternate alternating-exp exact interval PASS',len(rows),'rows; source hashes',actual)
