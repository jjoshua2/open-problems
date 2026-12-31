import sys
sys.set_int_max_str_digits(0)
import ast,base64,bisect,ctypes as C,gzip,json,hashlib,math,os,pathlib,resource,shutil,time
from fractions import Fraction as F
from decimal import Decimal
from itertools import product
import numpy as np
from scipy.sparse import coo_matrix,eye
from scipy.sparse.linalg import eigsh,spsolve
T=time.monotonic();ROOT=pathlib.Path('.');I=ROOT/'inputs';S=10**9
MU=[56611663*100]*2+[57053295*100]*4
NOM=F('-3378.6762368403315')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def git(p):
 b=p.read_bytes();return hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()
def mem():return int(next(x.split()[1]for x in open('/proc/meminfo')if x.startswith('MemAvailable:')))
def guard(s):
 assert time.monotonic()-T<1800 and mem()>=1048576 and resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<1536*1024 and shutil.disk_usage('.').free>=512*1024**2,s
def freeze(name,obj):pathlib.Path(name).write_text(json.dumps(obj,sort_keys=True,separators=(',',':'))+'\n')
assert len(os.sched_getaffinity(0))<=2 and mem()>=2621440 and shutil.disk_usage('.').free>=512*1024**2
assert sha(ROOT/'SHA256SUMS')=='2ec90ea224373b5f33df82363c70d2d38332d9f9e8be80a4186a1d81d5d170af'
assert sha(ROOT/'DESIGN.md')=='8dc9e6139132c9ba1ee0327204b41c291fdd93a74839fe20389fa19186d18f26'
PIN={
'TB-DMFT_309.h5':'87eab506fd1675c7a82865de1c0551902539c06c','TB-DMFT_309.json':'0c81fe79a02e1afea57584d5c9c5a0737e4697e8','TB-DMFT_309.py':'5ec2352ace16db147f1246ef7fa3fa3fb0f90659','TB-DMFT_19.h5':'35e82a35b607e9630926dc07e8d9d70ec9b6779a','donor_INDEPENDENT_AUDIT.md':'50b6a2fbdad3219f21eb41011a08d17e3793c53c','donor_README.md':'481efe731c6301256c005253377344fead0255d2','donor_generate.py':'e11222e791068bfb29b246455fbee1ae2175a18e','donor_parsed_hdf.json':'83658db9595ba500ea03caf96faad0daac37d6c2','donor_prior_source_manifest.json':'1c1d26b3751244b106fb2df883794a49c0eb109b','donor_retained19.b64':'7e0178cca7df803bc23bd65b8dd37a2ad781b6d3','donor_verify.py':'63a630bfe3d09cd50c32818462acf0ac83572e6e','prior_parser.py':'cda55fdfd49f12121b2166fb407c21f76dc41330','vendor_README.md':'1c32d415f014e02c105ff0b9a3fe573286744a92'}
for f,d in PIN.items():assert git(I/f)==d,f
assert (I/'TB-DMFT_309.h5').stat().st_size==8222936
meta=json.loads((I/'TB-DMFT_309.json').read_text(),parse_float=Decimal);assert (meta['instance_id'],meta['model'],meta['lattice'],meta['n_sites'])==('Impurity/TB-DMFT_309','Impurity','TB-DMFT',309)
assert all(r['dof']==1208 for r in meta['rows']) and min(F(r['energy'])for r in meta['rows'])==NOM
script=(I/'TB-DMFT_309.py').read_text()
for t in ('Nbath = 309','U = 2.3','J = 0.4','Up = U - 2.0 * J','withSOC = False','dd=False'):assert t in script,t
# Use prior audited HDF5 functions and separately enumerate exact source paths in read-only HDF image.
pns={};exec((I/'prior_parser.py').read_text().split('while True:')[0],pns)
def decode(path,n):
 raw=path.read_bytes();data=pns['parse'](raw)
 assert set(data)=={'up','down'}
 receipt=[];b=C.create_string_buffer(raw);handle=pns['l'].H5LTopen_file_image(b,len(raw),0);assert handle>=0
 keys=pns['keys'];read=pns['read'];channels={}
 try:
  l=pns['l']
  l.H5LTread_dataset_int.argtypes=[pns['I'],C.c_char_p,C.c_void_p]
  flag=C.c_int();rank=C.c_int();ty=C.c_int();sz=C.c_size_t();dims=(C.c_ulonglong*3)()
  assert l.H5LTget_dataset_ndims(handle,b'/e0/SpinOrbit',C.byref(rank))>=0 and rank.value==0
  assert l.H5LTget_dataset_info(handle,b'/e0/SpinOrbit',dims,C.byref(ty),C.byref(sz))>=0 and (ty.value,sz.value)==(8,1)
  assert l.H5LTread_dataset_int(handle,b'/e0/SpinOrbit',C.byref(flag))>=0 and flag.value==0
  receipt.append(['/e0/SpinOrbit',[],flag.value,1,'enum'])
  ints={}
  for k,w in [('U',2.3),('J',.4),('Up',1.4999999999999998)]:
   v,sh=read(handle,'/'+k);assert sh==[] and v==[w];ints[k]=F(v[0]);receipt.append(['/'+k,sh,[float(v[0]).hex()],8,'float'])
  reserve=100*(max(abs(ints['U']-F(23,10)),abs(ints['J']-F(4,10)),abs(ints['Up']-F(15,10)),abs(F(float(ints['Up'])-float(ints['J']))-F(11,10)))+F(1,2**46))
  assert reserve<F(2,10**12)
  for spin in ('up','down'):
   hpath='/e0/hloc/'+spin;v,sh=read(handle,hpath);assert sh==[3,3,2] and len(v)==18 and all(math.isfinite(x)for x in v) and all(v[i]==0 for i in range(18)if i not in (0,8,16))
   receipt.append([hpath,sh,[float(x).hex()for x in v],8,'float'])
   p='/bath/bath/'+spin
   rows=[];by=[[],[],[]]
   assert sorted(keys(handle,p),key=int)==['0','1','2']
   for j in sorted(keys(handle,p),key=int):
    assert sorted(keys(handle,p+'/'+j),key=int)==list(map(str,range(n)))
    for a in sorted(keys(handle,p+'/'+j),key=int):
     leaf=p+'/'+j+'/'+a
     assert set(keys(handle,leaf))>= {'eps','V'}
     e,esh=read(handle,leaf+'/eps');w,wsh=read(handle,leaf+'/V')
     assert esh==[] and len(e)==1 and wsh==[3,2] and len(w)==6 and all(math.isfinite(x)for x in e+w)
     assert all(w[k]==0 for k in (1,3,5)) and sum(x!=0 for x in w)==1
     k=next(k for k in range(3)if w[2*k]!=0);assert k==int(j);by[k].append((F(e[0]),F(w[2*k])))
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
 omitted=sum(abs(a)if 0<abs(a)<=F(2,10**14) else F(0) for h,vs in up for a in [h,*[b for e,v in vs for b in (e,v,v)]])*2
 assert omitted==0 and omitted+reserve<F(1,10**10)
 receipt.append(['reserve',str(reserve),str(omitted)])
 return data,up,receipt
ddata,dch,dreceipt=decode(I/'TB-DMFT_19.h5',19)
tdata,tch,treceipt=decode(I/'TB-DMFT_309.h5',309)
freeze('source_receipt.json',dict(pins=PIN,sha256={k:sha(I/k)for k in PIN},donor_paths=dreceipt,target_paths=treceipt,official_pin='f98923b811e2e8b76bb8ffd1bcebd13217828984',methods_pin='ed31bb0f7949cce5be9274bfa67a2d5e7d4383cc',shape={'up':3*309,'down':3*309,'e0':[3,3,2],'source_unique_eps':True,'source_zero_modes_per_channel':1}))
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
 return dict(lam=lam,w=w,margin=min(R),all_margins=R,size=len(G),tries=tries)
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
 # Exact repeated pairwise sum to avoid huge sequential intermediate denominators.
 def pair_sum(xs):
  while len(xs)>1:xs=[xs[i]+xs[i+1] if i+1<len(xs) else xs[i] for i in range(0,len(xs),2)]
  return xs[0] if xs else F(0)
 squares=[(a,es,[v*v for v in vs])for a,es,vs in ch]
 def both(t):
  if t in cache:return cache[t]
  p=[]
  for a,es,vs2 in squares:
   if t in es:return None
   sch=a-t-pair_sum([v/(e-t)for e,v in zip(es,vs2)if v])
   n=sum(e<t for e in es);p.append([n+int(sch<0),-1 if sch<0 else 1 if sch>0 else 0,str(sch),n])
  out=(2*sum(x[0]for x in p),p);cache[t]=out;return out
 return both,cache
def proposals(ch):
 out=[]
 for k,(a,es,vs)in enumerate(ch):
  M=np.diag([float(a),*map(float,es)]);M[0,1:]=M[1:,0]=list(map(float,vs))
  for i,e in enumerate(np.linalg.eigvalsh(M)):
   assert math.isfinite(e)
   out.extend((float(e),k,i,s) for s in range(2))
  guard('rank proposals')
 assert len(out)==1860
 return sorted(out)
def artifact_guard():
 guard('receipt')
 assert shutil.disk_usage('.').free>128*1024**2
def rank_slice(vals,both,stream,rows,stop):
 for i in range(len(rows),stop):
  x,k,l,s=vals[i];t=F(math.floor(x*S)-2,S)
  for j in range(1000):
   b=both(t)
   if b is not None and b[0]<=i:break
   stream.write(json.dumps(dict(status='rejected_tick',original_rank=i,t=str(t),reason='pole' if b is None else 'inertia',receipt=b),separators=(',',':'))+'\n')
   t-=F(1,S);artifact_guard()
  else:raise ValueError('rank proposal')
  row=[str(t),k,l,j,b[0],s]
  stream.write(json.dumps(dict(status='accepted',original_rank=i,endpoint=row,schur=b[1]),separators=(',',':'))+'\n')
  rows.append(row)
  if (i+1)%16==0 or i+1==stop:stream.flush();artifact_guard()
 return rows
def final_sorted(rows):
 assert len(rows)==1860
 vals=sorted(rows,key=lambda row:(F(row[0]),row[1],row[2],row[5]))
 # If any downward correction reordered positions, sort and exactly verify every rank.
 assert all(row[4]<=i for i,row in enumerate(vals));assert sorted(F(row[0])for row in vals)==[F(row[0])for row in vals]
 return vals
r0=[[F(0)]*309 for _ in range(3)];ch0=arrowheads(r0);both0,cache0=make_inertia(ch0)
v0=proposals(ch0)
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
ch=arrowheads(rr);both,cache=make_inertia(ch);vals=proposals(ch)
freeze('proposals.json',dict(scalar=[[float.hex(x),k,i,s]for x,k,i,s in v0],transfer=[[float.hex(x),k,i,s]for x,k,i,s in vals]))
R0=[];R=[]
with gzip.open('scalar_ranks.jsonl.gz','wt',compresslevel=1) as g0,gzip.open('transfer_ranks.jsonl.gz','wt',compresslevel=1) as g1:
 t=time.monotonic();rank_slice(v0,both0,g0,R0,16);dt0=time.monotonic()-t
 t=time.monotonic();rank_slice(vals,both,g1,R,16);dt1=time.monotonic()-t
 u0=len(cache0);u1=len(cache);assert u0>0 and u1>0
 pilot={};lt=[]
 for name,taucase,retain in [('scalar_row',[0]*6,False),('scalar_retained',[0]*6,True),('transfer_row',tau,False),('transfer_retained',tau,True)]:
  t=time.monotonic();pilot[name]=witness((3,3),taucase,retain);lt.append(time.monotonic()-t)
 freeze('local_pilots.json',pilot)
 f0=pathlib.Path('scalar_ranks.jsonl.gz').stat().st_size;f1=pathlib.Path('transfer_ranks.jsonl.gz').stat().st_size;fl=pathlib.Path('local_pilots.json').stat().st_size
 forecast=time.monotonic()-T+2*(dt0/u0*(1860-u0)+dt1/u1*(1860-u1)+sum(lt)/400*(4096-400))+120
 bytes_forecast=2*(f0/u0*(1860-u0)+f1/u1*(1860-u1)+fl/400*(4096-400))+sum(p.stat().st_size for p in I.iterdir())+f0+f1+fl+128*1024**2
 freeze('preflight.json',dict(first16_scalar=dt0,first16_transfer=dt1,unique_scalar=u0,unique_transfer=u1,local400_times=lt,forecast_s=forecast,forecast_bytes=bytes_forecast,free_bytes=shutil.disk_usage('.').free,pilot_bytes=[f0,f1,fl]))
 print('PREFLIGHT',forecast,bytes_forecast,flush=True);assert forecast<1650 and bytes_forecast<shutil.disk_usage('.').free
 rank_slice(v0,both0,g0,R0,1860);print('SCALAR RANKS PASS',flush=True)
 rank_slice(vals,both,g1,R,1860);print('TRANSFER RANKS PASS',flush=True)
R0=final_sorted(R0);R=final_sorted(R)
L0row=certify_local([0]*6,False,pilot['scalar_row']);L0ret=certify_local([0]*6,True,pilot['scalar_retained'])
freeze('scalar_receipts.json',dict(rank=R0,row=L0row,retained=L0ret,rank_receipts_sha256=sha(ROOT/'scalar_ranks.jsonl.gz')))
Lrow=certify_local(tau,False,pilot['transfer_row']);Lret=certify_local(tau,True,pilot['transfer_retained'])
freeze('candidate_receipts.json',dict(rank=R,row=Lrow,retained=Lret,rank_receipts_sha256=sha(ROOT/'transfer_ranks.jsonl.gz')))
def total(rank,local):
 e=[F(x[0])for x in rank];assert len(e)==1860 and sorted(e)==e
 L=F(local['local_min'],S)-F(1,10**10)
 return [L+sum(min(x,0)for x in e),L+sum(e[:1208])]
totals={k:total(r,l)for k,r,l in [('scalar_row',R0,L0row),('scalar_retained',R0,L0ret),('candidate_row',R,Lrow),('candidate_retained',R,Lret)]}
gains=[totals['candidate_retained'][i]-max(totals['scalar_row'][i],totals['scalar_retained'][i])for i in (0,1)]
deficits=[NOM-a for a in totals['candidate_retained']]
material=[g>=1 and 0<=d<=4 for g,d in zip(gains,deficits)]
result=dict(totals={k:list(map(str,v))for k,v in totals.items()},gains=list(map(str,gains)),nominal_deficits=list(map(str,deficits)),material=material,nominal=str(NOM),conditional_N=1208,scope=['all-Fock','conditional fixed N1208'],source='87eab506fd1675c7a82865de1c0551902539c06c',donor='7e0178cca7df803bc23bd65b8dd37a2ad781b6d3',time_seconds=time.monotonic()-T,rss_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,reservation='12e20ec3d6231d9a5148720e77daa721736f9b7b',audit='9ad6cb52e13825dff3ba5e5e6d7e8b8c6a719d7a0bcfedf1261a38641c9401c3')
freeze('result.json',result);print('RESULT',json.dumps(result),flush=True)
