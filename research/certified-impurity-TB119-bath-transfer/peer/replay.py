"""Independent TB119 star proof, pure exact rational checks with separately reconstructed HDF and CAR."""
import os,sys,time,resource,shutil,hashlib,json,gzip,base64,math,struct,ctypes as C,itertools
from fractions import Fraction as F
from pathlib import Path
T0=time.monotonic();P=Path(__file__).resolve().parent;I=P/'inputs'
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.sparse import coo_matrix,eye
from scipy.sparse.linalg import eigsh,spsolve
S=10**9;reserve=F(1,10**10)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def blob(p):
 b=p.read_bytes();return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
def mem():return int(next(x.split()[1]for x in open('/proc/meminfo')if x.startswith('MemAvailable:')))
def guard():
 assert mem()>=1048576 and time.monotonic()-T0<1750
 assert resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<1536*1024
def conv(x):
 if isinstance(x,F):return str(x)
 if isinstance(x,(list,tuple)):return [conv(y)for y in x]
 if isinstance(x,dict):return {str(k):conv(v)for k,v in x.items()}
 if isinstance(x,np.generic):return x.item()
 return x
def save(k,x):(P/k).write_text(json.dumps(conv(x),indent=2,sort_keys=True)+'\n')
def floor(x):return x.numerator//x.denominator
# Generic low-level HDF library dataset walker; no prior parser imported.
def parse_hdf(path):
 h=C.CDLL('libhdf5_serial.so.310');H=C.c_longlong;Pstr=C.c_char_p
 def fn(name,ret,args):
  f=getattr(h,name);f.restype=ret;f.argtypes=args;return f
 fn('H5open',C.c_int,[])()
 fn('H5Eset_auto2',C.c_int,[H,C.c_void_p,C.c_void_p])(0,None,None)
 f_open=fn('H5Fopen',H,[Pstr,C.c_uint,H]);f_close=fn('H5Fclose',C.c_int,[H])
 grp=fn('H5Gopen2',H,[H,Pstr,H]);gclose=fn('H5Gclose',C.c_int,[H])
 dopen=fn('H5Dopen2',H,[H,Pstr,H]);dclose=fn('H5Dclose',C.c_int,[H])
 link=fn('H5Lget_name_by_idx',C.c_ssize_t,[H,Pstr,C.c_int,C.c_int,C.c_ulonglong,C.c_void_p,C.c_size_t,H])
 dsp=fn('H5Dget_space',H,[H]);sclose=fn('H5Sclose',C.c_int,[H])
 dnd=fn('H5Sget_simple_extent_ndims',C.c_int,[H]);dims=fn('H5Sget_simple_extent_dims',C.c_int,[H,C.c_void_p,C.c_void_p])
 typ=fn('H5Dget_type',H,[H]);tclose=fn('H5Tclose',C.c_int,[H])
 tclass=fn('H5Tget_class',C.c_int,[H]);tsize=fn('H5Tget_size',C.c_size_t,[H]);torder=fn('H5Tget_order',C.c_int,[H])
 read=fn('H5Dread',C.c_int,[H,H,H,H,H,C.c_void_p])
 native=H.in_dll(h,'H5T_NATIVE_DOUBLE_g').value
 f=f_open(str(path).encode(),0,0);assert f>=0
 raw={}
 def keys(path):
  z=[]
  for i in range(10000):
   buf=C.create_string_buffer(1024);v=link(f,path.encode(),0,0,i,buf,1024,0)
   if v<0:break
   assert v<1024;z.append(buf.value.decode())
  return z
 def walk(path):
  for k in keys(path):
   name=path.rstrip('/')+'/'+k;g=grp(f,name.encode(),0)
   if g>=0:
    gclose(g);walk(name);continue
   d=dopen(f,name.encode(),0);assert d>=0
   sp=dsp(d);n=dnd(sp);assert n>=0
   sh=(C.c_ulonglong*max(n,1))();assert dims(sp,sh,None)==n
   shape=list(sh)[:n];size=math.prod(shape);typid=typ(d);cl=tclass(typid);sz=tsize(typid);order=torder(typid)
   r={'shape':shape,'class':cl,'width':sz,'order':order}
   if cl==1 and sz==8:
    arr=(C.c_double*size)();assert read(d,native,0,0,0,arr)>=0
    values=list(arr);assert all(math.isfinite(z)for z in values)
    r['hex']=[struct.pack('>d',v).hex()for v in values]
   else:
    # Preserve exact file-type raw storage for nonnumeric metadata if present.
    arr=C.create_string_buffer(size*sz);assert read(d,typid,0,0,0,arr)>=0;r['raw_hex']=arr.raw.hex()
   raw[name]=r;assert tclose(typid)>=0 and sclose(sp)>=0 and dclose(d)>=0
  guard()
 walk('/');assert f_close(f)>=0
 def val(n):
  item=raw[n];assert item['class']==1 and item['width']==8
  return [F(struct.unpack('>d',bytes.fromhex(z))[0])for z in item['hex']],item['shape']
 spins={}
 for spin in ('up','down'):
  a,sh=val('/e0/hloc/'+spin);assert sh==[3,3,2] and all(x==0 for j,x in enumerate(a)if j not in (0,8,16))
  channels=[[]for _ in range(3)]
  pref='/bath/bath/'+spin+'/'
  es=sorted([path for path in raw if path.startswith(pref)and path.endswith('/eps')],key=lambda x:tuple(map(int,x[len(pref):-4].strip('/').split('/'))))
  assert len(es)==len([x for x in raw if x.startswith(pref)and x.endswith('/V')])
  for ep in es:
   e,esh=val(ep);v,vsh=val(ep[:-3]+'V')
   assert esh==[] and len(e)==1 and vsh==[3,2] and all(v[j]==0 for j in (1,3,5)) and sum(z!=0 for z in v)==1
   k=next(j//2 for j,x in enumerate(v)if x);channels[k].append((e[0],v[2*k]))
  spins[spin]=([a[j]for j in (0,8,16)],channels)
 assert spins['up']==spins['down']
 E,Cs=spins['up'];assert E[1]==E[2] and Cs[1]==Cs[2]
 for c in Cs:assert len({e for e,v in c})==len(c) and sum(e==0 for e,v in c)==1 and all(v!=0 for e,v in c)
 assert all(len(c)==len(Cs[0])for c in Cs)
 return raw,E,Cs
# Spin-major independent literal CAR. Original interleaved ordering only for donor frozen weight matching/numeric deterministic order.
def old_to_new(x):
 # original impurity orbital interleaved then bath interleaved; new up block of six then down block.
 return sum(((x>>(2*j+s))&1)<<(j+6*s)for j in range(6)for s in (0,1))
def new_to_old(x):
 return sum(((x>>(j+6*s))&1)<<(2*j+s)for j in range(6)for s in (0,1))
def action(x,ops):
 # ops as literal written left-to-right, apply right-to-left.
 v=1
 for i,create in reversed(ops):
  occ=(x>>i)&1
  if occ==int(create):return None
  if (x&((1<<i)-1)).bit_count()%2:v=-v
  x^=1<<i
 return x,v
def adj(ops):return tuple((i,not k)for i,k in reversed(ops))
def opterms():
 out=[]
 for a,b in itertools.product(range(3),repeat=2):
  q=((a,True),(6+a,False),(b,False),(6+b,True))
  out += [('SF',q,4*S//10),('SF',adj(q),4*S//10)]
 for a,b in itertools.combinations(range(3),2):
  q=((a,True),(6+a,True),(b,False),(6+b,False))
  out += [('PH',q,-4*S//10),('PH',adj(q),-4*S//10)]
 return out
TERMS=opterms()
def blocks(mu,tau,retain):
 groups={}
 for oldx in range(4096):
  x=old_to_new(oldx);assert new_to_old(x)==oldx
  groups.setdefault(((x&63).bit_count(),(x>>6).bit_count()),[]).append(x)
 assert len(groups)==49 and sum(map(len,groups.values()))==4096 and max(map(len,groups.values()))==400
 coeff_count={'SF':0,'PH':0,'hybrid':0,'self':0};B={}
 for ch,G in sorted(groups.items()):
  ix={x:i for i,x in enumerate(G)};rows=[]
  for i,x in enumerate(G):
   n=[[x>>(s*6+k)&1 for s in (0,1)]for k in range(3)]
   diag=23*sum(a*b for a,b in n)
   for a,b in itertools.combinations(range(3),2):
    diag+=15*(n[a][0]*n[b][1]+n[a][1]*n[b][0])+11*(n[a][0]*n[b][0]+n[a][1]*n[b][1])
   diag-=8*sum(sum(z)==1 for z in n)
   d=diag*S//10-sum(mu[2*k+s]*n[k][s]for k in range(3)for s in (0,1))
   raw={'SF':{},'PH':{}}
   for name,op,c in TERMS:
    z=action(x,op)
    if z:
     y,sg=z;raw[name][y]=raw[name].get(y,0)+sg*c
   # Verify printed ordered SF and PH by independently calculated occupancy support and self term.
   assert raw['SF'].get(x,0)==-8*S//10*sum(z==[1,0]for z in n)
   coeff_count['self']+=bool(raw['SF'].get(x,0))
   expected={'SF':{},'PH':{}}
   for a,b in itertools.combinations(range(3),2):
    y=x^(1<<a)^(1<<(a+6))^(1<<b)^(1<<(b+6))
    if sum(n[a])==1 and n[a]==n[b][::-1]:expected['SF'][y]=8*S//10
    if n[a] in ([0,0],[1,1])and n[b] in ([0,0],[1,1])and n[a]!=n[b]:expected['PH'][y]=4*S//10
   row={i:d}
   for name in ('SF','PH'):
    real={y:abs(v)for y,v in raw[name].items()if y!=x and v}
    assert real==expected[name]
    for y,v in real.items():
     coeff_count[name]+=1
     if retain:assert ix[y]not in row;row[ix[y]]=-v
     else:row[i]-=v
   # Physical extracted mode hybrid, only its absolute magnitude enters.
   for k,s in itertools.product(range(3),(0,1)):
    a=k+6*s;b=k+3+6*s;t=tau[2*k+s]
    zz=[z for z in (action(x,((a,True),(b,False))),action(x,((b,True),(a,False))))if z]
    if ((x>>a)&1)!=((x>>b)&1):
     assert len(zz)==1 and abs(zz[0][1])==1
     y=zz[0][0];assert ix[y]not in row;row[ix[y]]=-t;coeff_count['hybrid']+=1
    else:assert not zz
   rows.append(row)
  assert all(z==rows[j].get(i) and (i==j or z<=0)for i,row in enumerate(rows)for j,z in row.items())
  B[ch]=(G,rows)
 return B,coeff_count
def tau_ticks(r):
 out=[]
 for v in r:
  q=sum(x*x for x in v)
  t=math.isqrt(floor(q*S*S))+1 if q else 0
  assert F(t*t,S*S)>=q
  out.extend([t,t])
 return out
def rowmargin(rows,w,lam):
 assert len(rows)==len(w) and all(type(z)is int and z>0 for z in w)
 M=[sum(v*w[j]for j,v in r.items())-lam*w[i]for i,r in enumerate(rows)]
 assert min(M)>0
 return min(M)
def local_proposal(G,rows):
 ij=[(i,j,v/S)for i,r in enumerate(rows)for j,v in r.items()]
 rr,cc,vv=zip(*ij)
 M=coo_matrix((vv,(rr,cc)),shape=(len(G),)*2).tocsr()
 eig=np.linalg.eigvalsh(M.toarray())[0] if len(G)<10 else eigsh(M,k=1,which='SA',tol=1e-10,v0=np.ones(len(G)),return_eigenvectors=False)[0]
 assert np.isfinite(eig)
 lam=math.floor(eig*S)-1000
 for attempt in range(5):
  y=spsolve(M-(lam/S)*eye(len(G),format='csr'),np.ones(len(G)))
  if np.all(y>0):
   w=[max(1,round(float(v/max(y))*10**12))for v in y]
   margins=[sum(v*w[j]for j,v in r.items())-lam*w[i]for i,r in enumerate(rows)]
   if min(margins)>0:return dict(lam=lam,w=w,minimum_margin=rowmargin(rows,w,lam),size=len(G),attempt=attempt)
  lam-=10**(attempt+4)
 raise AssertionError('fixed positivity proposal failed')
def local_all(mu,tau,retain,preflight=False):
 B,trans=blocks(mu,tau,retain);res={};t=time.monotonic()
 if preflight:
  G,rows=B[3,3];res[str((3,3))]=local_proposal(G,rows);secs=time.monotonic()-t
 else:secs=0
 for ch,(G,rows) in B.items():
  guard()
  if str(ch)not in res:res[str(ch)]=local_proposal(G,rows)
  # Store exact mask order in original representation and independent row count.
  res[str(ch)]['order']=[new_to_old(x)for x in G]
 l=min((v['lam'],tuple(map(int,k[1:-1].split(', '))),v['size'],v['minimum_margin'])for k,v in res.items())
 return dict(local_min=l,witness=res,transitions=trans,rows=4096),secs
# Exact rational Schur calculation with separate positive/negative denominator terms.
def inertia(ch,t):
 e0,es,v=ch;assert t not in es
 under=[j for j,e in enumerate(es)if e<t];over=[j for j,e in enumerate(es)if e>t]
 # independent grouping: subtract positive-pole terms, add negative-pole terms.
 left=e0-t+sum(v[j]*v[j]/(t-es[j])for j in under)-sum(v[j]*v[j]/(es[j]-t)for j in over)
 return len(under)+int(left<0),left
def channels(E,Cs,mu,r):
 return [(E[k]+F(mu[2*k],S),[e for e,v in Cs[k]],[v-x for (e,v),x in zip(Cs[k],r[k])])for k in range(3)]
def free_proposal(ch):
 e0,es,v=ch
 mat=np.diag([float(e0)]+list(map(float,es)));mat[0,1:]=mat[1:,0]=list(map(float,v))
 vals=np.linalg.eigvalsh(mat);assert np.all(np.isfinite(vals))
 out=[]
 for i,z in enumerate(vals):
  t=F(math.floor(z*S)-2,S)
  for _ in range(1000):
   if t not in es and inertia(ch,t)[0]<=i:break
   t-=F(1,S)
  else:raise AssertionError('inertia proposal')
  out.append(t)
 return out
def rank_check(ch,points,preflight=False):
 cache={};firsttime=0;start=time.monotonic()
 for i,x in enumerate(points):
  if x not in cache:
   counts,sch=zip(*(inertia(c,x)for c in ch));cache[x]=(sum(counts)*2,counts,sch)
  assert cache[x][0]<=i
  if i==15:firsttime=time.monotonic()-start;guard()
 return dict(endpoints=points,distinct=[(x,*v)for x,v in cache.items()],count=len(points)),firsttime
def main():
 os.sched_setaffinity(0,{2,3});resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2))
 assert mem()>=2621440 and shutil.disk_usage(P).free>=512*1024**2
 assert sha(P/'DESIGN.md')=='64c64d61565fee2107fcd7b48abcf540bafebabd812fecd385023e0e7e7bfb08'
 for line in (P/'INPUTS.sha256').read_text().splitlines():
  h,f=line.split(maxsplit=1);assert sha(I/f)==h
 pins={'TB-DMFT_119.h5':'e4e65195a0fc7204eae3a67c1d134984007040f3','TB-DMFT_119.json':'2f18955ed6b2a08a1885057a05032660d1314e7f','TB-DMFT_119.py':'ca0a5ac706954cd297d2cd89ffc8787c4431e4b4','vendor_README.md':'1c32d415f014e02c105ff0b9a3fe573286744a92','vendor_119.md':'9410e7976400ce3a2e714851f67a123d4aa81b4b','TB-DMFT_19.h5':'35e82a35b607e9630926dc07e8d9d70ec9b6779a','donor_retained19.b64':'7e0178cca7df803bc23bd65b8dd37a2ad781b6d3','donor_parsed_hdf.json':'83658db9595ba500ea03caf96faad0daac37d6c2','donor_verify.py':'63a630bfe3d09cd50c32818462acf0ac83572e6e','donor_generate.py':'e11222e791068bfb29b246455fbee1ae2175a18e','donor_README.md':'481efe731c6301256c005253377344fead0255d2','donor_INDEPENDENT_AUDIT.md':'50b6a2fbdad3219f21eb41011a08d17e3793c53c','donor_prior_source_manifest.json':'1c1d26b3751244b106fb2df883794a49c0eb109b','prior_parser.py':'cda55fdfd49f12121b2166fb407c21f76dc41330'}
 for k,v in pins.items():assert blob(I/k)==v,(k,blob(I/k))
 src=json.loads((I/'TB-DMFT_119.json').read_text(),parse_float=F)
 assert src['instance_id']=='Impurity/TB-DMFT_119' and all(r['dof']==466 for r in src['rows'])
 nominal=min(r['energy']for r in src['rows']);assert nominal==F('-1307.5645416735742')
 assert all(s in (I/'TB-DMFT_119.py').read_text()for s in ('Nbath = 119','U = 2.3','J = 0.4','withSOC = False','dd=False'))
 raw19,E19,C19=parse_hdf(I/'TB-DMFT_19.h5');raw119,E119,C119=parse_hdf(I/'TB-DMFT_119.h5')
 assert len(C19[0])==19 and len(C119[0])==119
 olddata=next(x for x in json.loads((I/'donor_parsed_hdf.json').read_text())if x['name']=='TB-DMFT_19')['data']
 for spin in ('up','down'):
  def compare(path,v):
   h=raw19[path];assert h['shape']==v[1] and h['hex']==[struct.pack('>d',float(x)).hex()for x in v[0]]
  compare('/e0/hloc/'+spin,olddata[spin][0])
  pref='/bath/bath/'+spin+'/'
  eps=sorted([n for n in raw19 if n.startswith(pref)and n.endswith('/eps')],key=lambda x:tuple(map(int,x[len(pref):-4].strip('/').split('/'))))
  assert len(eps)==len(olddata[spin][1])
  for path,pair in zip(eps,olddata[spin][1]):compare(path,pair[0]);compare(path[:-3]+'V',pair[1])
 save('hdf-bits.json',{'19':raw19,'119':raw119,'source_pins':pins})
 donor=json.loads(gzip.decompress(base64.b64decode((I/'donor_retained19.b64').read_text())))
 pp=list(map(F,donor['proposal']));assert pp[:2]==[F(56611663,10000000),F(57053295,10000000)]
 mu=[int(pp[0]*S)]*2+[int(pp[1]*S)]*4
 r19=[pp[2:21],pp[21:],pp[21:]]
 tau19=tau_ticks(r19);assert tau19==donor['tau_upper']
 B,tr=blocks(mu,tau19,True)
 mins=[]
 for ch,(G,rows) in B.items():
  z=donor['witness'][str(ch)];margin=rowmargin(rows,z['w'],z['lam']);mins.append((z['lam'],ch,len(G),margin))
 assert conv(min(mins))==donor['local_min']
 free19=list(map(F,donor['free_lowers']));assert len(free19)==120
 freq,_=rank_check(channels(E19,C19,mu,r19),free19)
 assert F(min(mins)[0],S)+sum(min(x,0)for x in free19)-reserve==F(donor['grand'])
 assert F(min(mins)[0],S)+sum(free19[:78])-reserve==F(donor['fixed'])
 print('donor exact endpoint and all rows/ranks verified',flush=True)
 # Single fixed transfer from authenticated binary64 source.
 r119=[];mapping=[]
 for k in (0,1):
  knot=sorted((e,x/v)for (e,v),x in zip(C19[k],r19[k])if e)
  assert len(knot)==18 and all(knot[j][0]<knot[j+1][0]for j in range(17))
  r=[]
  for e,v in C119[k]:
   if e==0:q=v;ratio=F(1);tag='zero';w=None
   else:
    if e<=knot[0][0]:ratio=knot[0][1];tag='left';w=None
    elif e>=knot[-1][0]:ratio=knot[-1][1];tag='right';w=None
    else:
     j=next(j for j in range(17)if knot[j][0]<=e<=knot[j+1][0])
     x,y=knot[j];z,p=knot[j+1];w=(e-x)/(z-x);ratio=(1-w)*y+w*p;tag=j
    clipped=max(F(0),min(F(1),ratio))
    q=F((1 if v>0 else -1)*floor(abs(v)*clipped*S),S)
   r.append(q);mapping.append((k,e,v,ratio,tag,w,q,v-q))
  r119.append(r)
 r119.append(r119[1]);save('interpolation.json',mapping)
 allout={}
 t0r=[F(0)]*119
 for mode,rv in [('scalar',[t0r]*3),('transfer',r119)]:
  ch=channels(E119,C119,mu,rv);tt=tau_ticks(rv)
  e=sorted(free_proposal(ch[0])*2+free_proposal(ch[1])*4)
  assert len(e)==720
  # Fixed resource-only first16 global checks plus first largest local block before rest.
  if mode=='scalar':
   start=time.monotonic()
   check,_=rank_check(ch,e[:16]);fsecs=time.monotonic()-start
   BB,_=blocks(mu,tt,False);G,rows=BB[3,3];start=time.monotonic();z=local_proposal(G,rows);lsecs=time.monotonic()-start
   forecast=time.monotonic()-T0+2*(fsecs/16*(2*720-16)+lsecs/400*(4*4096-400))+120
   save('preflight.json',{'rank_seconds':fsecs,'local_seconds':lsecs,'forecast_seconds':forecast})
   assert forecast<1650
  free,_=rank_check(ch,e)
  by={}
  for retain in (False,True):
   loc,_=local_all(mu,tt,retain)
   L=F(loc['local_min'][0],S)
   grand=L+sum(min(p,0)for p in e)-reserve
   fixed=L+sum(e[:466])-reserve
   by['retained' if retain else 'row']=dict(grand=grand,fixed=fixed,local=loc)
   print('finished',mode,retain,str(grand),str(fixed),flush=True)
  allout[mode]=dict(tau=tt,free=free,local=by)
 save('independent-receipts.json',allout)
 scalar=allout['scalar']['local'];cand=allout['transfer']['local']['retained']
 scores={}
 for key in ('grand','fixed'):
  b=max(scalar['row'][key],scalar['retained'][key]);v=cand[key];gain=v-b;deficit=nominal-v
  scores[key]=dict(baseline=b,candidate=v,gain=gain,nominal_deficit=deficit,material=gain>=1 and deficit<=4)
 save('independent-result.json',dict(scores=scores,nominal=nominal,source_pins=pins,donor_grand=donor['grand'],donor_fixed=donor['fixed'],
  hdf_sizes=[len(raw19),len(raw119)],rank_receipts=2*720,local_rows=4*4096,elapsed=time.monotonic()-T0,rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
 print('independent complete',conv(scores),flush=True)
if __name__=='__main__':main()
