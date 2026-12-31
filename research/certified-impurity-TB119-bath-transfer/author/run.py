import ast,base64,bisect,ctypes as C,gzip,json,hashlib,math,os,pathlib,resource,shutil,time
from fractions import Fraction as F
from decimal import Decimal
from itertools import product
import numpy as np
from scipy.sparse import coo_matrix,eye
from scipy.sparse.linalg import eigsh,spsolve
T=time.monotonic();ROOT=pathlib.Path('.');I=ROOT/'inputs';S=10**9
MU=[56611663*100]*2+[57053295*100]*4
NOM=F('-1307.5645416735742')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def git(p):
 b=p.read_bytes();return hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()
def mem():return int(next(x.split()[1]for x in open('/proc/meminfo')if x.startswith('MemAvailable:')))
def guard(s):
 assert time.monotonic()-T<1800 and mem()>=1048576 and resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<1536*1024 and shutil.disk_usage('.').free>=512*1024**2,s
def freeze(name,obj):pathlib.Path(name).write_text(json.dumps(obj,sort_keys=True,separators=(',',':'))+'\n')
assert len(os.sched_getaffinity(0))<=2 and mem()>=2621440 and shutil.disk_usage('.').free>=512*1024**2
assert sha(ROOT/'SHA256SUMS')=='b28293185ce9aa58f31508db4c806cd5289d22c80832d03faf4902230d33bcc4'
assert sha(ROOT/'DESIGN.md')=='64c64d61565fee2107fcd7b48abcf540bafebabd812fecd385023e0e7e7bfb08'
PIN={
'TB-DMFT_119.h5':'e4e65195a0fc7204eae3a67c1d134984007040f3','TB-DMFT_119.json':'2f18955ed6b2a08a1885057a05032660d1314e7f','TB-DMFT_119.py':'ca0a5ac706954cd297d2cd89ffc8787c4431e4b4','TB-DMFT_19.h5':'35e82a35b607e9630926dc07e8d9d70ec9b6779a','donor_INDEPENDENT_AUDIT.md':'50b6a2fbdad3219f21eb41011a08d17e3793c53c','donor_README.md':'481efe731c6301256c005253377344fead0255d2','donor_generate.py':'e11222e791068bfb29b246455fbee1ae2175a18e','donor_parsed_hdf.json':'83658db9595ba500ea03caf96faad0daac37d6c2','donor_prior_source_manifest.json':'1c1d26b3751244b106fb2df883794a49c0eb109b','donor_retained19.b64':'7e0178cca7df803bc23bd65b8dd37a2ad781b6d3','donor_verify.py':'63a630bfe3d09cd50c32818462acf0ac83572e6e','prior_parser.py':'cda55fdfd49f12121b2166fb407c21f76dc41330','vendor_119.md':'9410e7976400ce3a2e714851f67a123d4aa81b4b','vendor_README.md':'1c32d415f014e02c105ff0b9a3fe573286744a92'}
for f,d in PIN.items():assert git(I/f)==d,f
assert (I/'TB-DMFT_119.h5').stat().st_size==3180392
meta=json.loads((I/'TB-DMFT_119.json').read_text(),parse_float=Decimal);assert (meta['instance_id'],meta['model'],meta['lattice'],meta['n_sites'])==('Impurity/TB-DMFT_119','Impurity','TB-DMFT',119)
assert all(r['dof']==466 for r in meta['rows']) and min(F(r['energy'])for r in meta['rows'])==NOM
script=(I/'TB-DMFT_119.py').read_text()
for t in ('Nbath = 119','U = 2.3','J = 0.4','Up = U - 2.0 * J','withSOC = False','dd=False'):assert t in script,t
# Use prior audited HDF5 functions and separately enumerate exact source paths in read-only HDF image.
pns={};exec((I/'prior_parser.py').read_text().split('while True:')[0],pns)
def decode(path,n):
 raw=path.read_bytes();data=pns['parse'](raw)
 assert set(data)=={'up','down'}
 receipt=[];b=C.create_string_buffer(raw);handle=pns['l'].H5LTopen_file_image(b,len(raw),0);assert handle>=0
 keys=pns['keys'];read=pns['read'];channels={}
 try:
  for spin in ('up','down'):
   hpath='/e0/hloc/'+spin;v,sh=read(handle,hpath);assert sh==[3,3,2] and len(v)==18 and all(math.isfinite(x)for x in v) and all(v[i]==0 for i in range(18)if i not in (0,8,16))
   receipt.append([hpath,sh,[float(x).hex()for x in v],8,'float'])
   p='/bath/bath/'+spin
   rows=[];by=[[],[],[]]
   for j in sorted(keys(handle,p),key=int):
    for a in sorted(keys(handle,p+'/'+j),key=int):
     leaf=p+'/'+j+'/'+a
     assert set(keys(handle,leaf))>= {'eps','V'}
     e,esh=read(handle,leaf+'/eps');w,wsh=read(handle,leaf+'/V')
     assert esh==[] and len(e)==1 and wsh==[3,2] and len(w)==6 and all(math.isfinite(x)for x in e+w)
     assert all(w[k]==0 for k in (1,3,5)) and sum(x!=0 for x in w)==1
     k=next(k for k in range(3)if w[2*k]!=0);by[k].append((F(e[0]),F(w[2*k])))
     rows.append([[e,esh],[w,wsh]])
     receipt.append([leaf+'/eps',esh,[float(x).hex()for x in e],8,'float'])
     receipt.append([leaf+'/V',wsh,[float(x).hex()for x in w],8,'float'])
   assert data[spin]==[[v,sh],rows] or data[spin]==[(v,sh),[[(x[0][0],x[0][1]),(x[1][0],x[1][1])]for x in rows]]
   assert len(rows)==3*n
   for z in by:
    assert len(z)==n and len(set(e for e,w in z))==n and sum(e==0 for e,w in z)==1
   channels[spin]=[(F(v[8*k]),by[k])for k in range(3)]
 finally:pns['h'].H5Fclose(handle)
 up=channels['up'];dn=channels['down']
 assert all(a==b and sorted(x)==sorted(y)for (a,x),(b,y)in zip(up,dn))
 assert up[1][0]==up[2][0] and sorted(up[1][1])==sorted(up[2][1])
 return data,up,receipt
ddata,dch,dreceipt=decode(I/'TB-DMFT_19.h5',19)
tdata,tch,treceipt=decode(I/'TB-DMFT_119.h5',119)
freeze('source_receipt.json',dict(pins=PIN,sha256={k:sha(I/k)for k in PIN},donor_paths=dreceipt,target_paths=treceipt,official_pin='f98923b811e2e8b76bb8ffd1bcebd13217828984',methods_pin='ed31bb0f7949cce5be9274bfa67a2d5e7d4383cc',shape={'up':3*119,'down':3*119,'e0':[3,3,2],'source_unique_eps':True,'source_zero_modes_per_channel':1}))
print('SOURCE PASS',flush=True)
# Prior donor binary readback, literal exact donor witness replay; no target candidate arithmetic.
old=next(x for x in json.loads((I/'donor_parsed_hdf.json').read_text())if x['name']=='TB-DMFT_19')
assert json.loads(json.dumps(ddata))==old['data']
dns={'__name__':'donor_check'};exec((I/'donor_verify.py').read_text(),dns)
z=dns['read'](str(I/'donor_retained19.b64'));assert dns['verify'](old,z,True)==(F('-226.6234754581'),)*2
P=None
for s in ast.parse((I/'donor_generate.py').read_text()).body:
 if isinstance(s,ast.Assign) and any(isinstance(x,ast.Name) and x.id=='P' for x in s.targets):
  P=json.loads(ast.literal_eval(s.value.args[0]),parse_float=Decimal)[1]
p=list(map(F,P));assert p==list(map(F,z['proposal'])) and p[0]*S==MU[0] and p[1]*S==MU[2] and len(p)==40
print('DONOR PASS',flush=True)
guard('source and donor')
# Rank endpoint and local certificate routines, exactly frozen donor numerical proposal policies.
def dd(x):
 n=[(x>>i)&1 for i in range(6)]
 return 23*sum(n[2*i]*n[2*i+1]for i in range(3))+sum(15*(n[2*i]*n[2*j+1]+n[2*i+1]*n[2*j])+11*(n[2*i]*n[2*j]+n[2*i+1]*n[2*j+1])for i in range(3)for j in range(i))-8*sum(sum(n[2*i:2*i+2])==1 for i in range(3))
groups={(a,b):[]for a,b in product(range(7),repeat=2)}
for x in range(4096):groups[(x&1365).bit_count(),(x&2730).bit_count()].append(x)
assert len(groups)==49 and sum(map(len,groups.values()))==4096 and len(groups[3,3])==400
def build_rows(c,tau,retain):
 G=groups[c];ix={x:i for i,x in enumerate(G)};rows=[]
 for i,x in enumerate(G):
  n=[(x>>j)&1 for j in range(6)];r={i:dd(x&63)*S//10-sum(a*b for a,b in zip(MU,n))}
  for j in range(6):
   if ((x>>j)&1)!=((x>>(j+6))&1):
    k=ix[x^(1<<j)^(1<<(j+6))]
    if tau[j]:assert k not in r;r[k]=-tau[j]
  for a in range(3):
   for b in range(a):
    A=n[2*a:2*a+2];B=n[2*b:2*b+2]
    if A in ([1,0],[0,1]) and B==A[::-1]:h=8*S//10
    elif A in ([0,0],[1,1]) and B in ([0,0],[1,1]) and A!=B:h=4*S//10
    else:continue
    if retain:
     k=ix[x^(3<<(2*a))^(3<<(2*b))];assert k not in r;r[k]=-h
    else:r[i]-=h
  rows.append(r)
 assert all(v==rows[j].get(i) and (i==j or v<=0)for i,r in enumerate(rows)for j,v in r.items())
 return rows
def witness(c,tau,retain):
 rows=build_rows(c,tau,retain);G=groups[c];ii=[];jj=[];vv=[]
 for i,r in enumerate(rows):
  for j,v in r.items():ii.append(i);jj.append(j);vv.append(v/S)
 M=coo_matrix((vv,(ii,jj)),shape=(len(G),len(G))).tocsr()
 e=np.linalg.eigvalsh(M.toarray())[0]if len(G)<10 else eigsh(M,k=1,which='SA',tol=1e-10,v0=np.ones(len(G)),return_eigenvectors=False)[0]
 lam=math.floor(e*S)-1000;tries=[]
 for attempt in range(5):
  y=spsolve(M-(lam/S)*eye(len(G),format='csr'),np.ones(len(G)))
  if np.all(np.isfinite(y)) and np.all(y>0):
   w=[max(1,round(float(v/max(y))*10**12))for v in y];R=[sum(v*w[j]for j,v in r.items())-lam*w[i]for i,r in enumerate(rows)]
   tries.append([lam,min(R)])
   if min(R)>0:break
  else:tries.append([lam,'not positive'])
  lam-=10**(attempt+4)
 else:raise ValueError('positive-vector proposal failed')
 return dict(lam=lam,w=w,margin=min(R),size=len(G),tries=tries)
def certify_local(tau,retain,early=None):
 out={}if early is None else {str((3,3)):early}
 for c in sorted(groups):
  if str(c)not in out:out[str(c)]=witness(c,tau,retain)
  guard('local')
 assert len(out)==49 and sum(x['size']for x in out.values())==4096
 return dict(local_min=min(x['lam']for x in out.values()),witness=out)
def arrowheads(r):
 return [(tch[k][0]+F(MU[2*k],S),tuple(e for e,v in tch[k][1]),tuple(v-a for (_,v),a in zip(tch[k][1],r[k])))for k in range(3)]
def make_inertia(ch):
 cache={}
 def per(k,t):
  key=(k,t)
  if key in cache:return cache[key]
  a,es,vs=ch[k]
  if t in es:return None
  sch=a-t-sum(v*v/(e-t)for e,v in zip(es,vs));n=sum(e<t for e in es)+int(sch<0);cache[key]=(n,(-1 if sch<0 else 1 if sch>0 else 0));return cache[key]
 def both(t):
  # duplicate spins exactly, preserve channels separately
  p=[per(k,t)for k in range(3)]
  if any(x is None for x in p):return None
  return 2*sum(x[0]for x in p),p
 return per,both
def proposals(ch,per):
 out=[]
 for k,(a,es,vs)in enumerate(ch):
  M=np.diag([float(a),*map(float,es)]);M[0,1:]=M[1:,0]=list(map(float,vs))
  vals=np.linalg.eigvalsh(M)
  for i,e in enumerate(vals):
   t=F(math.floor(e*S)-2,S)
   for j in range(1000):
    p=per(k,t)
    if p is not None and p[0]<=i:break
    t-=F(1,S)
   else:raise ValueError('rank proposal')
   out.append((t,k,i,j))
  guard('rank proposals')
 return sorted(out+out)
def ranks(ch,vals,both,already=None):
 rec=[]if already is None else already
 for i in range(len(rec),len(vals)):
  t,k,l,j=vals[i];b=both(t);assert b is not None and b[0]<=i
  rec.append([str(t),k,l,j,b[0],b[1]])
  guard('rank')
 assert len(rec)==720 and len(vals)==720
 return rec
r0=[[F(0)]*119 for _ in range(3)];ch0=arrowheads(r0);per0,both0=make_inertia(ch0)
v0=proposals(ch0,per0)
# Preflight exact global 16 sorted ranks, re-evaluate fresh (not cached from proposal).
_,preboth=make_inertia(ch0);t=time.monotonic();first=[]
for i,(x,k,l,j)in enumerate(v0[:16]):
 b=preboth(x);assert b is not None and b[0]<=i;first.append([str(x),k,l,j,b[0],b[1]])
dt=time.monotonic()-t
t=time.monotonic();w0=witness((3,3),[0]*6,True);localtime=time.monotonic()-t
# Conservative global total (1440) even if duplicates; counts include all remaining rank checks and all four local blocks.
forecast=time.monotonic()-T+2*((dt/16)*(1440-16)+(localtime/400)*(4*4096-400))+120
freeze('preflight.json',dict(first16_global_rank_s=dt,largest_local_400_row_s=localtime,remaining_global_rank_checks=1424,remaining_local_rows=4*4096-400,forecast_s=forecast))
print('PREFLIGHT',forecast,flush=True);assert forecast<1650
R0=ranks(ch0,v0,both0,first);L0row=certify_local([0]*6,False);L0ret=certify_local([0]*6,True,w0)
freeze('scalar_receipts.json',dict(rank=R0,row=L0row,retained=L0ret))
# Sole target transfer; exact rational knots ordering in donor's literal source.
rr=[];mapping={}
for k in (0,1):
 dvals=dch[k][1];pvals=p[2:21]if k==0 else p[21:40]
 knots=sorted((e,d/v)for (e,v),d in zip(dvals,pvals)if e!=0)
 assert len(knots)==18 and all(a[0]<b[0]for a,b in zip(knots,knots[1:]))
 es=[e for e,y in knots];rows=[];r=[]
 for e,v in tch[k][1]:
  if e==0:
   a=v;rho=F(1);src='zero'
  else:
   i=bisect.bisect_right(es,e)
   if i==0:rho=knots[0][1];src='left'
   elif i==len(es):rho=knots[-1][1];src='right'
   else:
    x,y=knots[i-1];xx,yy=knots[i];rho=y+(yy-y)*(e-x)/(xx-x);src=[i-1,i]
   rho0=rho;rho=max(F(0),min(F(1),rho));a=F((abs(v)*rho*S).numerator//(abs(v)*rho*S).denominator,S)*(1 if v>0 else -1)
  assert abs(a)<=abs(v)
  rows.append(dict(e=str(e),V=str(v),r=str(a),rho=str(rho),source=src,residual=str(v-a)));r.append(a)
 rr.append(r);mapping[str(k)]=dict(knots=[[str(e),str(y)]for e,y in knots],rows=rows)
# Orbitals 1 and 2 possibly permuted; transfer exact matching source tuple (epsilon,V) not index assumption.
match={pair:a for pair,a in zip(tch[1][1],rr[1])};rr.append([match[pair]for pair in tch[2][1]])
tau=[]
for k,r in enumerate(rr):
 z=sum(a*a for a in r);v=math.isqrt((z*S*S).numerator//(z*S*S).denominator)+1 if z else 0
 assert F(v*v,S*S)>=z;tau.extend([v,v])
freeze('interpolation.json',dict(mu=[str(F(m,S))for m in MU],mapping=mapping,orbital2=[str(a)for a in rr[2]],tau=tau))
ch=arrowheads(rr);per,both=make_inertia(ch);vals=proposals(ch,per);R=ranks(ch,vals,both);Lrow=certify_local(tau,False);Lret=certify_local(tau,True)
freeze('candidate_receipts.json',dict(rank=R,row=Lrow,retained=Lret))
def total(rank,local):
 e=[F(x[0])for x in rank];assert len(e)==720 and sorted(e)==e
 L=F(local['local_min'],S)-F(1,10**10)
 return [L+sum(min(x,0)for x in e),L+sum(e[:466])]
totals={k:total(r,l)for k,r,l in [('scalar_row',R0,L0row),('scalar_retained',R0,L0ret),('candidate_row',R,Lrow),('candidate_retained',R,Lret)]}
gains=[totals['candidate_retained'][i]-max(totals['scalar_row'][i],totals['scalar_retained'][i])for i in (0,1)]
deficits=[NOM-a for a in totals['candidate_retained']]
material=[g>=1 and 0<=d<=4 for g,d in zip(gains,deficits)]
result=dict(totals={k:list(map(str,v))for k,v in totals.items()},gains=list(map(str,gains)),nominal_deficits=list(map(str,deficits)),material=material,nominal=str(NOM),conditional_N=466,scope=['all-Fock','conditional fixed N466'],source='e4e65195a0fc7204eae3a67c1d134984007040f3',donor='7e0178cca7df803bc23bd65b8dd37a2ad781b6d3',time_seconds=time.monotonic()-T,rss_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,reservation='5766ce6c4492f17584f933b459cc66b76eab5726',audit='39c5ab42894cbca3d87eaba168a675ac3e0e872a69a2659ee8d21de7137c8c0c')
freeze('result.json',result);print('RESULT',json.dumps(result),flush=True)
