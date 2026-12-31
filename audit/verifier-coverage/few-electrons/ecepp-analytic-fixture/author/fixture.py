import json,hashlib,time,resource,importlib.util
from fractions import Fraction as F
from pathlib import Path
from math import factorial
from decimal import Decimal
start=time.monotonic()
def blob(p):
 b=Path(p).read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
assert blob('tables.json')=='dcabde2d49f85afbf92bbe93aa581aaf203ea880'
assert blob('pr42-ecp.py')=='e74c0fec56e12ad0c0bfb2ddf0767e4325080b10'
on=json.load(open('be-on-archived.json'));off=json.load(open('be-off-archived.json'))
meta={x['id']:x for x in json.load(open('metadata.json'))}
for p,j in [('be-on-archived.json',on),('be-off-archived.json',off)]:
 m=meta[j['instance_id']];assert blob(p)==m['sha'] and j['params']==m['params']
 assert j['model']=='Atom' and j['n_electrons']==2 and j['params']['Z']==4 and j['params']['core_electrons']==2
 assert j['params']['N_up']==j['params']['N_dn']==1 and j['params']['basis']=='none'
assert {k:v for k,v in on['params'].items() if k!='variant'}=={k:v for k,v in off['params'].items() if k!='variant'}
j=json.load(open('tables.json'),parse_float=Decimal)['ecepp']['Be'];assert j['core']==2
alpha,w=map(F,j['polarization']);a0,w0=F(13,250),F(128279,200000)
assert (alpha,w)==(a0,w0)
prior=json.load(open('cpp-parameters.json'))['params']['Be']
assert F(prior['alpha'])==alpha and F(prior['r0_CASINO'])==w
gamma=F(prior['gamma_MOLPRO']);assert gamma!=1/w**2
# Source-level identity only. Do not import or execute the verifier.
src=Path('pr42-ecp.py').read_text()
assert 'if polar or k != "polarization"' in src
assert 'name, polar = "ecepp", m["polar"] is not None' in src
assert 'F = jnp.sum(v * (jnp.expm1(-(d / w) ** 2) ** 2 / d ** 3)' in src
assert 'e = e - alpha / 2 * jnp.sum(F * F, axis=1)' in src
# Positive degree-80 Taylor sum plus geometric tail, inverted.
def expneg(x):
 S=sum(F(x)**k/factorial(k) for k in range(81))
 tail=F(x)**81/factorial(81)/(1-F(x,82))
 assert S>1 and tail>0
 return F(1,S+tail),F(1,S)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):
 x=[p*q for p in a for q in b];return min(x),max(x)
def scale(a,x):return mul(a,(x,x))
def sq(a):
 lo,hi=a;return (min(lo*lo,hi*hi) if lo*hi>0 else F(0),max(lo*lo,hi*hi))
def rad(k,w):
 ex=expneg(k*k)
 return scale(sq((1-ex[1],1-ex[0])),1/(k*w)**2)
def enc(a):return [str(x) for x in a]
def directed_decimal(a,places=18):
 s=10**places
 def fmt(x):
  sg='-' if x<0 else '';x=abs(x);return f'{sg}{x//s}.{x%s:0{places}d}'
 return [fmt(int(a[0]*s//1)),fmt(int(-(-a[1]*s//1)))]
def result(a):
 assert a[1]-a[0]<F(1,10**12)
 return {'exact':enc(a),'directed_18dp':directed_decimal(a)}
out={'scope':'analytic/source fixture only; actual parser/JAX gate BLOCKED','source_blobs':{p:blob(p) for p in ['tables.json','pr42-ecp.py','be-on-archived.json','be-off-archived.json']},'molpro_gamma_distinct':str(gamma),'cases':{}}
for tag,aa,ww in [('original_decimal',alpha,w),('serialized_binary64',F.from_float(float(alpha)),F.from_float(float(w)))]:
 if tag=='serialized_binary64':
  assert F.from_float(2*float(w))==2*ww # fixed coordinate multiplication exact
 A=rad(1,ww);B=rad(2,ww)
 assert A[0]>0 and B[0]>0
 out['cases'][tag]={'alpha':str(aa),'w':str(ww),'A1':result(A),'A2':result(B),'orientations':{}}
 for name,c,unit in [('parallel',1,(1,0,0)),('perpendicular',0,(0,1,0)),('opposite',-1,(-1,0,0))]:
  one=scale(add(sq(A),sq(B)),-aa/2)
  delta=scale(mul(A,B),-aa*c)
  # direct field square as alternate formula independent of one+delta form
  if c: full=scale(sq(add(A,scale(B,c))),-aa/2)
  else: full=one
  summed=add(one,delta);assert max(full[0],summed[0])<=min(full[1],summed[1])
  assert (max(full[0]-one[1],one[0]-full[1])>F(1,10**8)) if c else full==one
  assert delta[1]<0 if c==1 else (delta[0]>0 if c==-1 else delta==(0,0))
  pts=[(ww,0,0),tuple(2*ww*x for x in unit)]
  assert pts[0]!=pts[1]
  out['cases'][tag]['orientations'][name]={'cos':c,'coordinates':[[str(v) for v in p] for p in pts],
    'swapped_coordinates':[[str(v) for v in p] for p in pts[::-1]],'one_body':result(one),'full':result(full),'full_minus_one':result(delta),'noCPP_analytic_zero':'0','swap_invariant':True}
out['runtime']={'jax':str(importlib.util.find_spec('jax')),'jaxlib':str(importlib.util.find_spec('jaxlib'))}
assert out['runtime']=={'jax':'None','jaxlib':'None'}
out['exp_bounds']={str(x):result(expneg(x)) for x in (1,4)}
Path('fixture.json').write_text(json.dumps(out,indent=2))
for mode,rs in out['cases'].items():
 for key,v in rs['orientations'].items():print(mode,key,'full',v['full']['directed_18dp'],'one',v['one_body']['directed_18dp'],'delta',v['full_minus_one']['directed_18dp'])
print('analytic interval gates PASS; paired parser/evaluator BLOCKED; no energy score; elapsed',time.monotonic()-start,'peak KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
