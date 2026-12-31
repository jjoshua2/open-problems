"""Independent TB119 star proof, pure exact rational checks with separately reconstructed HDF and CAR."""
import os,sys,time,resource,shutil,hashlib,json,gzip,base64,math,struct,ctypes as C,itertools
from fractions import Fraction as F
from pathlib import Path
sys.set_int_max_str_digits(0)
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
 assert resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<1536*1024 and shutil.disk_usage(P).free>128*1024**2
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
 E,Cs=spins['up'];assert E[1]==E[2] and sorted(Cs[1])==sorted(Cs[2])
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
 left=e0-t+balanced([v[j]*v[j]/(t-es[j])for j in under if v[j]])-balanced([v[j]*v[j]/(es[j]-t)for j in over if v[j]])
 return len(under)+int(left<0),left
def channels(E,Cs,mu,r):
 return [(E[k]+F(mu[2*k],S),[e for e,v in Cs[k]],[v-x for (e,v),x in zip(Cs[k],r[k])])for k in range(3)]
def rank_check(ch,points,preflight=False):
 cache={};firsttime=0;start=time.monotonic()
 for i,x in enumerate(points):
  if x not in cache:
   counts,sch=zip(*(inertia(c,x)for c in ch));cache[x]=(sum(counts)*2,counts,sch)
  assert cache[x][0]<=i
  if i==15:firsttime=time.monotonic()-start;guard()
 return dict(endpoints=points,distinct=[(x,*v)for x,v in cache.items()],count=len(points)),firsttime
def balanced(v):
 if not v:return F(0)
 while len(v)>1:v=[sum(v[j:j+2])for j in range(0,len(v),2)]
 return v[0]
def source_guard(raw,E,C):
 def val(n):
  z=raw[n]; assert z['shape']==[] and z['class']==1 and z['width']==8
  return F(struct.unpack('>d',bytes.fromhex(z['hex'][0]))[0])
 flag=raw['/e0/SpinOrbit'];assert flag['shape']==[] and flag['width']==1 and flag['class']==8 and flag['raw_hex']=='00'
 U,J,Up=(val('/'+q)for q in ('U','J','Up'))
 assert (U,J,Up)==tuple(map(F,(2.3,.4,1.4999999999999998)))
 err=100*(max(abs(U-F(23,10)),abs(J-F(4,10)),abs(Up-F(15,10)),abs(F(float(Up)-float(J))-F(11,10)))+F(1,2**46))
 terms=list(E)+[e for c in C for e,v in c]+[x for c in C for e,v in c for x in (v,v)]
 terms*=2
 omitted=sum(abs(x)for x in terms if abs(x)<=F(2,10**14))
 assert err<F(2,10**12) and omitted==0 and err+omitted<reserve
 return dict(nonzero_terms=sum(bool(x)for x in terms),omission=omitted,interaction_reserve=err,flags=flag)
def proposal(ch):
 val=[]
 for k,c in enumerate(ch):
  a,es,v=c;mat=np.diag([float(a)]+list(map(float,es)));mat[0,1:]=mat[1:,0]=list(map(float,v))
  z=np.linalg.eigvalsh(mat);assert np.isfinite(z).all()
  for i,w in enumerate(z):
   val.extend([(float(w),k,i,s)for s in (0,1)])
 assert len(val)==1860
 return sorted(val)
def ranks(ch,val,cache,rows,stream,stop):
 start=time.monotonic()
 for i in range(len(rows),stop):
  x,k,l,s=val[i];t=F(math.floor(x*S)-2,S)
  for j in range(1000):
   if any(t in c[1]for c in ch):receipt=None
   elif t in cache:receipt=cache[t]
   else:
    ab=[inertia(c,t)for c in ch]
    receipt=(2*sum(n for n,z in ab),[(n,z,n-int(z<0))for n,z in ab]);cache[t]=receipt
   if receipt is not None and receipt[0]<=i:break
   stream.write(json.dumps(conv(dict(reject=i,endpoint=t,receipt=receipt)),separators=(',',':'))+'\n')
   t-=F(1,S);guard()
  else:raise AssertionError('rank cap')
  row=[t,k,l,j,receipt[0],s];rows.append(row)
  stream.write(json.dumps(conv(dict(rank=i,endpoint=row,receipt=receipt[1])),separators=(',',':'))+'\n')
  if (i+1)%16==0 or i+1==stop:stream.flush();guard()
 return time.monotonic()-start
def solve_local(B,early):
 res={str((3,3)):early}
 for ch,(G,rows)in B.items():
  if str(ch)not in res:res[str(ch)]=local_proposal(G,rows)
  z=res[str(ch)];assert rowmargin(rows,z['w'],z['lam'])==z['minimum_margin']
  z['order']=[new_to_old(x)for x in G]
  guard()
 return dict(local_min=min(z['lam']for z in res.values()),witness=res,rows=4096)
def main():
 os.sched_setaffinity(0,{2,3});resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2))
 assert mem()>=2621440 and shutil.disk_usage(P).free>=512*1024**2
 assert sha(P/'DESIGN.md')=='8dc9e6139132c9ba1ee0327204b41c291fdd93a74839fe20389fa19186d18f26'
 for line in (P/'INPUTS.sha256').read_text().splitlines():
  h,k=line.split(maxsplit=1);assert sha(I/k)==h
 pins={'TB-DMFT_309.h5':'87eab506fd1675c7a82865de1c0551902539c06c','TB-DMFT_309.json':'0c81fe79a02e1afea57584d5c9c5a0737e4697e8','TB-DMFT_309.py':'5ec2352ace16db147f1246ef7fa3fa3fb0f90659','vendor_README.md':'1c32d415f014e02c105ff0b9a3fe573286744a92','TB-DMFT_19.h5':'35e82a35b607e9630926dc07e8d9d70ec9b6779a','donor_retained19.b64':'7e0178cca7df803bc23bd65b8dd37a2ad781b6d3','donor_parsed_hdf.json':'83658db9595ba500ea03caf96faad0daac37d6c2','donor_verify.py':'63a630bfe3d09cd50c32818462acf0ac83572e6e','donor_generate.py':'e11222e791068bfb29b246455fbee1ae2175a18e','donor_README.md':'481efe731c6301256c005253377344fead0255d2','donor_INDEPENDENT_AUDIT.md':'50b6a2fbdad3219f21eb41011a08d17e3793c53c','donor_prior_source_manifest.json':'1c1d26b3751244b106fb2df883794a49c0eb109b','prior_parser.py':'cda55fdfd49f12121b2166fb407c21f76dc41330'}
 for k,v in pins.items():assert blob(I/k)==v,(k,blob(I/k))
 src=json.loads((I/'TB-DMFT_309.json').read_text(),parse_float=F)
 assert src['instance_id']=='Impurity/TB-DMFT_309' and all(r['dof']==1208 for r in src['rows'])
 nominal=min(r['energy']for r in src['rows']);assert nominal==F('-3378.6762368403315')
 assert all(s in (I/'TB-DMFT_309.py').read_text()for s in ('Nbath = 309','U = 2.3','J = 0.4','withSOC = False','dd=False'))
 raw19,E19,C19=parse_hdf(I/'TB-DMFT_19.h5');raw309,E309,C309=parse_hdf(I/'TB-DMFT_309.h5')
 assert len(C19[0])==19 and len(C309[0])==309 and len(raw309)==3723
 srcguard=source_guard(raw309,E309,C309);assert srcguard['nonzero_terms']==5562
 donor_guard=source_guard(raw19,E19,C19)
 save('hdf-bits.json',{'19':raw19,'309':raw309,'pins':pins,'source_guard':srcguard,'donor_guard':donor_guard})
 olddata=next(x for x in json.loads((I/'donor_parsed_hdf.json').read_text())if x['name']=='TB-DMFT_19')['data']
 for spin in ('up','down'):
  def check(path,v):
   h=raw19[path];assert h['shape']==v[1] and h['hex']==[struct.pack('>d',float(x)).hex()for x in v[0]]
  check('/e0/hloc/'+spin,olddata[spin][0])
  pref='/bath/bath/'+spin+'/'
  eps=sorted([n for n in raw19 if n.startswith(pref)and n.endswith('/eps')],key=lambda x:tuple(map(int,x[len(pref):-4].strip('/').split('/'))))
  assert len(eps)==len(olddata[spin][1])
  for path,pair in zip(eps,olddata[spin][1]):check(path,pair[0]);check(path[:-3]+'V',pair[1])
 donor=json.loads(gzip.decompress(base64.b64decode((I/'donor_retained19.b64').read_text())))
 pp=list(map(F,donor['proposal']));assert pp[:2]==[F(56611663,10000000),F(57053295,10000000)]
 mu=[int(pp[0]*S)]*2+[int(pp[1]*S)]*4
 r19=[pp[2:21],pp[21:],pp[21:]];tau19=tau_ticks(r19);assert tau19==donor['tau_upper']
 B,tr=blocks(mu,tau19,True);mins=[]
 for ch,(G,rows) in B.items():
  z=donor['witness'][str(ch)];mins.append((z['lam'],ch,len(G),rowmargin(rows,z['w'],z['lam'])))
 assert conv(min(mins))==donor['local_min']
 free19=list(map(F,donor['free_lowers']));assert len(free19)==120
 chk,_=rank_check(channels(E19,C19,mu,r19),free19)
 assert F(min(mins)[0],S)+sum(min(x,0)for x in free19)-reserve==F(donor['grand'])==F('-226.6234754581')
 assert F(min(mins)[0],S)+sum(free19[:78])-reserve==F(donor['fixed'])
 save('donor-proof.json',{'ranks':chk,'local_min':min(mins),'grand':donor['grand'],'fixed':donor['fixed'],'actual_rows':4096})
 print('donor/source PASS',flush=True)
 r309=[];mapping={}
 for k in (0,1):
  knot=sorted((e,x/v)for (e,v),x in zip(C19[k],r19[k])if e)
  assert len(knot)==18 and all(knot[j][0]<knot[j+1][0]for j in range(17))
  r=[];records=[]
  for e,v in C309[k]:
   if e==0:q=v;rho=F(1)
   else:
    if e<=knot[0][0]:ratio=knot[0][1]
    elif e>=knot[-1][0]:ratio=knot[-1][1]
    else:
     j=next(j for j in range(17)if knot[j][0]<=e<=knot[j+1][0]);x,y=knot[j];z,p=knot[j+1];w=(e-x)/(z-x);ratio=(1-w)*y+w*p
    rho=max(F(0),min(F(1),ratio));q=F((1 if v>0 else -1)*floor(abs(v)*rho*S),S)
   assert abs(q)<=abs(v);r.append(q);records.append({'e':e,'V':v,'r':q,'rho':rho,'residual':v-q})
  mapping[str(k)]={'knots':knot,'rows':records};r309.append(r)
 bypair=dict(zip(C309[1],r309[1]));r309.append([bypair[pair]for pair in C309[2]])
 save('interpolation.json',mapping)
 r0=[F(0)]*309;allout={};locpilot={};rawbytes=[];rtime=[];ltime=[]
 with gzip.open(P/'scalar-rank.jsonl.gz','wt',compresslevel=3) as sf,gzip.open(P/'transfer-rank.jsonl.gz','wt',compresslevel=3)as tf:
  for mode,rv,stream in [('scalar',[r0]*3,sf),('transfer',r309,tf)]:
   ch=channels(E309,C309,mu,rv);tt=tau_ticks(rv);v=proposal(ch);cache={};rows=[]
   assert ch[1][0]==ch[2][0] and sorted(zip(ch[1][1],ch[1][2]))==sorted(zip(ch[2][1],ch[2][2]))
   dt=ranks(ch,v,cache,rows,stream,16);u=len(cache);assert u>0
   rawbytes.append((sum(len(json.dumps(conv(x),separators=(',',':')))for x in cache.items())+sum(len(json.dumps(conv(x)))for x in rows),u));rtime.append((dt,u))
   allout[mode]={'ch':ch,'tau':tt,'proposals':v,'cache':cache,'rows':rows,'stream':stream}
   for keep in (False,True):
    B,tr=blocks(mu,tt,keep);G,rs=B[3,3];t=time.monotonic();z=local_proposal(G,rs);lt=time.monotonic()-t
    locpilot[mode,keep]=(B,z,tr);ltime.append(lt)
  local_bytes=sum(len(json.dumps(conv(z)))for B,z,tr in locpilot.values())
  forecast=time.monotonic()-T0+2*(sum(dt/u*(1860-u)for dt,u in rtime)+sum(ltime)/400*(4096-400))+120
  bytes_forecast=2*(sum(b/u*(1860-u)for b,u in rawbytes)+local_bytes/400*(4096-400))+sum(p.stat().st_size for p in I.iterdir())+sum(b for b,u in rawbytes)+local_bytes+128*1024**2
  save('preflight.json',{'ranks':rtime,'largest_local':ltime,'forecast_seconds':forecast,'forecast_bytes':bytes_forecast})
  print('preflight',forecast,bytes_forecast,flush=True);assert forecast<1650 and bytes_forecast<shutil.disk_usage(P).free
  for mode,o in allout.items():
   ranks(o['ch'],o['proposals'],o['cache'],o['rows'],o['stream'],1860)
   o['rows'].sort(key=lambda x:(x[0],x[1],x[2],x[5]));assert all(r[4]<=i for i,r in enumerate(o['rows']))
   e=[r[0]for r in o['rows']];assert sorted(e)==e
   o['free']={'grand':sum(min(x,0)for x in e),'fixed':sum(e[:1208])};o['local']={}
   for keep in (False,True):
    B,z,tr=locpilot[mode,keep];loc=solve_local(B,z);loc['transitions']=tr
    L=F(loc['local_min'],S)
    o['local']['retained'if keep else 'row']={'grand':L+o['free']['grand']-reserve,'fixed':L+o['free']['fixed']-reserve,'local':loc}
   print('complete class',mode,len(o['rows']),len(o['cache']),flush=True)
  for o in allout.values():
   o['distinct']=len(o['cache'])
   for k in ('cache','ch','stream'):del o[k]
 save('independent-receipts.json',allout)
 scores={}
 for key in ('grand','fixed'):
  b=max(allout['scalar']['local'][k][key]for k in ('row','retained'));v=allout['transfer']['local']['retained'][key];g=v-b;deficit=nominal-v
  scores[key]=dict(baseline=b,candidate=v,gain=g,nominal_deficit=deficit,material=g>=1 and deficit<=4)
 save('independent-result.json',dict(scores=scores,nominal=nominal,pins=pins,source_guard=srcguard,donor_grand=donor['grand'],donor_fixed=donor['fixed'],rank_receipts=3720,local_rows=16384,conditional_N=1208,elapsed=time.monotonic()-T0,rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,streams={p.name:sha(p)for p in P.glob('*.jsonl.gz')}))
 print('independent complete',conv(scores),flush=True)
if __name__=='__main__':main()
