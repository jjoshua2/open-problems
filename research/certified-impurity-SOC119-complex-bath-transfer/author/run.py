import sys
sys.set_int_max_str_digits(0)
import ast,base64,bisect,ctypes as C,gzip,json,hashlib,math,os,pathlib,resource,shutil,time
from fractions import Fraction as F
from decimal import Decimal
from itertools import product
import numpy as np
from scipy.sparse import coo_matrix,eye
from scipy.sparse.linalg import eigsh,spsolve
T=time.monotonic();I=pathlib.Path('inputs');S=10**9;MU=[F(56611663,10**7),F(57053295,10**7),F(57053295,10**7)]
NOM=F('-1305.3902308399847');Z=(F(0),F(0));UP=[0,1,1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def git(p):
 b=p.read_bytes();return hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()
def mem():return int(next(x.split()[1]for x in open('/proc/meminfo')if x.startswith('MemAvailable:')))
def guard(s):
 assert time.monotonic()-T<1800 and mem()>=1048576 and resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<1536*1024 and shutil.disk_usage('.').free>=1024**3,s
def freeze(name,obj):pathlib.Path(name).write_text(json.dumps(obj,sort_keys=True,separators=(',',':'))+'\n')
assert len(os.sched_getaffinity(0))<=2 and mem()>=2621440 and shutil.disk_usage('.').free>=1024**3
assert sha(pathlib.Path('SHA256SUMS'))=='32d490d6e4def53cdd02fba969d01594e63864cb1059b8539693d50f06f45825' and sha(pathlib.Path('DESIGN.md'))=='bc862e6c25765925363618b39b83f6b47726b97c2a7b60c7e8c54374fe2dade4'
PIN={'TB-DMFT-SOC_119.h5':'a9c9d90b357469a5f48cf4b5d105f033d8d6b926','TB-DMFT-SOC_119.json':'dbdfa6fda8f17eb217567cbea80d1171a8e1dea3','TB-DMFT-SOC_119.py':'5ce23ff1d3d86485f936c3675484d594ed67e0b2','TB-DMFT_19.h5':'35e82a35b607e9630926dc07e8d9d70ec9b6779a','donor_INDEPENDENT_AUDIT.md':'50b6a2fbdad3219f21eb41011a08d17e3793c53c','donor_README.md':'481efe731c6301256c005253377344fead0255d2','donor_generate.py':'e11222e791068bfb29b246455fbee1ae2175a18e','donor_parsed_hdf.json':'83658db9595ba500ea03caf96faad0daac37d6c2','donor_retained19.b64':'7e0178cca7df803bc23bd65b8dd37a2ad781b6d3','donor_verify.py':'63a630bfe3d09cd50c32818462acf0ac83572e6e','prior_parser.py':'cda55fdfd49f12121b2166fb407c21f76dc41330','vendor_README.md':'1c32d415f014e02c105ff0b9a3fe573286744a92'}
for f,d in PIN.items():assert git(I/f)==d,f
assert (I/'TB-DMFT-SOC_119.h5').stat().st_size==3192680
m=json.loads((I/'TB-DMFT-SOC_119.json').read_text(),parse_float=Decimal)
assert (m['instance_id'],m['model'],m['lattice'],m['n_sites'])==('Impurity/TB-DMFT-SOC_119','Impurity','TB-DMFT-SOC',119)
assert all(x['dof']==438 for x in m['rows']) and min(F(x['energy'])for x in m['rows'])==NOM
for s in ('Nbath = 119','U = 2.3','J = 0.4','Up = U - 2.0 * J','withSOC = True','dd=False'):assert s in (I/'TB-DMFT-SOC_119.py').read_text()
def add(x,y):return x[0]+y[0],x[1]+y[1]
def neg(x):return -x[0],-x[1]
def sub(x,y):return add(x,neg(y))
def conj(x):return x[0],-x[1]
def mul(x,y):return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def sc(x,c):return x[0]*c,x[1]*c
def abs2(x):return x[0]**2+x[1]**2
def div(x,y):return sc(mul(x,conj(y)),1/abs2(y))
def ssum(xs):
 a=Z
 for x in xs:a=add(a,x)
 return a
def cx(a):return complex(float(a[0]),float(a[1]))
def ser(a):return [str(x)for x in a]
def ceilabs(q):
 if q==0:return 0
 k=math.isqrt((q*S*S).numerator//(q*S*S).denominator)
 return k if F(k*k,S*S)==q else k+1
def trunc(v):return (1 if v>=0 else -1)*F((abs(v)*S).numerator//(abs(v)*S).denominator,S)
pns={};exec((I/'prior_parser.py').read_text().split('while True:')[0],pns)
raw=(I/'TB-DMFT-SOC_119.h5').read_bytes();memblock=C.create_string_buffer(raw);f=pns['l'].H5LTopen_file_image(memblock,len(raw),0);assert f>=0
l=pns['l'];l.H5LTread_dataset_int.argtypes=[pns['I'],C.c_char_p,C.c_void_p]
read=pns['read'];keys=pns['keys']
def read_int(path,expected,typ,size):
 rank=C.c_int();dims=(C.c_ulonglong*3)();ty=C.c_int();sz=C.c_size_t();z=C.c_int()
 assert l.H5LTget_dataset_ndims(f,path.encode(),C.byref(rank))>=0 and rank.value==0
 assert l.H5LTget_dataset_info(f,path.encode(),dims,C.byref(ty),C.byref(sz))>=0 and (ty.value,sz.value)==(typ,size)
 assert l.H5LTread_dataset_int(f,path.encode(),C.byref(z))>=0 and z.value==expected
 return dict(path=path,value=z.value,type=typ,size=size)
source=[];channels=[];imagdiag=F(0);offdiag_tiny=F(0);omitted=F(0)
def omit(c):
 # Safe upper bound on any entry dropped by float absolute <=1e-14; larger exact than 2e-14 cannot drop.
 return abs(c[0])+abs(c[1]) if abs2(c)<=F(2,10**14)**2 else F(0)
try:
 assert set(keys(f,'/e0/hloc'))==set(keys(f,'/bath/bath'))=={'ud_0','ud_1'}
 flag=read_int('/e0/SpinOrbit',1,8,1)
 structs=[read_int('/e0/gf_struct/'+str(k)+'/1',3,0,8)for k in (0,1)]
 ints={}
 for k,target in [('U',2.3),('J',.4),('Up',1.4999999999999998)]:
  x,sh=read(f,'/'+k);assert sh==[] and x==[target];ints[k]=F(x[0]);source.append(['/'+k,sh,[float(v).hex()for v in x]])
 for s in ('ud_0','ud_1'):
  hpath='/e0/hloc/'+s;v,sh=read(f,hpath);assert sh==[3,3,2] and all(math.isfinite(x)for x in v);source.append([hpath,sh,[float(x).hex()for x in v]])
  rawh=[[(F(v[2*(3*i+j)]),F(v[2*(3*i+j)+1]))for j in range(3)]for i in range(3)]
  assert all(rawh[i][j]==conj(rawh[j][i])for i in range(3)for j in range(3)if i!=j)
  imagdiag+=sum(abs(rawh[i][i][1])for i in range(3))
  h=[[sc(add(rawh[i][j],conj(rawh[j][i])),F(1,2))for j in range(3)]for i in range(3)]
  assert all(h[i][j]==conj(h[j][i])for i in range(3)for j in range(3))
  omitted+=sum(omit(x)for row in h for x in row)
  p='/bath/bath/'+s;assert sorted(keys(f,p),key=int)==['0','1','2']
  fam=[]
  for a in range(3):
   pp=p+'/'+str(a);assert sorted(keys(f,pp),key=int)==list(map(str,range(119)));r=[]
   for j in range(119):
    leaf=pp+'/'+str(j);e,esh=read(f,leaf+'/eps');v,vsh=read(f,leaf+'/V');assert esh==[] and len(e)==1 and vsh==[3,2] and len(v)==6 and all(math.isfinite(x)for x in e+v)
    source.extend([[leaf+'/eps',esh,[float(x).hex()for x in e]],[leaf+'/V',vsh,[float(x).hex()for x in v]]])
    e=F(e[0]);vv=[(F(v[2*i]),F(v[2*i+1]))for i in range(3)]
    assert vv[a]!=Z
    omitted+=omit((e,F(0)))+2*sum(omit(c)for c in vv)
    r.append((e,vv))
   assert len(set(e for e,v in r))==119 and sum(e==0 for e,v in r)==1
   fam.append(r)
  channels.append((h,fam))
finally:pns['h'].H5Fclose(f)
# Conservative bound for at-most 100 interaction coefficients incl binary arithmetic rounding; one reserve jointly covers.
inter_res=100*(max(abs(ints['U']-F(23,10)),abs(ints['J']-F(4,10)),abs(ints['Up']-F(15,10)),abs(F(float(ints['Up'])-float(ints['J']))-F(11,10)))+F(1,2**46))
assert inter_res<F(2,10**12) and omitted==0 and inter_res+omitted<F(1,10**10)
freeze('source_receipt.json',dict(pins=PIN,sha256={k:sha(I/k)for k in PIN},paths=source,flag=flag,structs=structs,interaction={k:str(v)for k,v in ints.items()},imaginary_diagonal_abs=str(imagdiag),omitted_abs_bound=str(omitted),interaction_reserve_bound=str(inter_res),one_reserve='1/10000000000',hermitian='real-energy quadratic form, all offdiagonal pairs exact conjugates',families='2x3x119 complete'))
print('SOURCE PASS reserve guards',flush=True)
# Donor authentic raw, exact prior proof.
ddata=pns['parse']((I/'TB-DMFT_19.h5').read_bytes());old=next(x for x in json.loads((I/'donor_parsed_hdf.json').read_text())if x['name']=='TB-DMFT_19')
assert json.loads(json.dumps(ddata))==old['data']
dns={'__name__':'donor_check'};exec((I/'donor_verify.py').read_text(),dns)
z=dns['read'](str(I/'donor_retained19.b64'));assert dns['verify'](old,z,True)==(F('-226.6234754581'),)*2
P=None
for a in ast.parse((I/'donor_generate.py').read_text()).body:
 if isinstance(a,ast.Assign)and any(isinstance(x,ast.Name)and x.id=='P'for x in a.targets):P=json.loads(ast.literal_eval(a.value.args[0]),parse_float=Decimal)[1]
p=list(map(F,P));assert p==list(map(F,z['proposal'])) and p[:2]==MU[:2] and len(p)==40
donor=[]
for a in range(3):
 es=[];vs=[]
 for e,v in ddata['up'][1]:
  if v[0][2*a]:es.append(F(e[0][0]));vs.append(F(v[0][2*a]))
 r=p[2:21]if a==0 else p[21:40]
 assert len(es)==len(vs)==len(r)==19
 k=sorted((e,d/v)for e,v,d in zip(es,vs,r)if e!=0)
 assert len(k)==18 and all(a[0]<b[0]for a,b in zip(k,k[1:]))
 donor.append(k)
print('DONOR PASS',flush=True);guard('source')
# Local sparse comparison; exact bit masks in physical up/down impurity order.
groups={k:[]for k in range(13)}
for x in range(4096):groups[x.bit_count()].append(x)
assert len(groups)==13 and sum(map(len,groups.values()))==4096 and len(groups[6])==924
def imp(m,s):return 2*m+int(s!=UP[m])
def mode(s,a):return 6+3*s+a
def dd(x):
 n=[x>>i&1 for i in range(6)]
 v=23*sum(n[2*i]*n[2*i+1]for i in range(3))+sum(15*(n[2*i]*n[2*j+1]+n[2*i+1]*n[2*j])+11*(n[2*i]*n[2*j]+n[2*i+1]*n[2*j+1])for i in range(3)for j in range(i))-8*sum(sum(n[2*i:2*i+2])==1 for i in range(3))
 return v
def act(x,ops):
 sg=1
 for j,d in ops:
  if (x>>j&1)!=(d==-1):return None
  sg*=(-1)**((x&((1<<j)-1)).bit_count());x^=1<<j
 return x,sg
def rows(k,tau,retain):
 G=groups[k];ix={x:i for i,x in enumerate(G)};out=[]
 for i,x in enumerate(G):
  n=[x>>j&1 for j in range(6)];r={i:dd(x&63)*S//10-sum(int(MU[j//2]*S)*n[j]for j in range(6))}
  for s,b,a in product(range(2),range(3),range(3)):
   j=imp(b,s);l=mode(s,a);val=tau[s][b][a]
   y=act(x,[(l,-1),(j,1)]) or act(x,[(j,-1),(l,1)])
   if y is not None and val:
    f,sg=y;assert f==x^(1<<j)^(1<<l) and sg in(-1,1);f=ix[f]
    r[f]=r.get(f,0)-val
  for a in range(3):
   for b in range(a):
    A=n[2*a:2*a+2];B=n[2*b:2*b+2]
    if A in ([1,0],[0,1]) and B==A[::-1]:h=8*S//10
    elif A in ([0,0],[1,1]) and B in ([0,0],[1,1]) and A!=B:h=4*S//10
    else:continue
    if retain:
     j=ix[x^(3<<(2*a))^(3<<(2*b))];r[j]=r.get(j,0)-h
    else:r[i]-=h
  out.append(r)
 assert all(v==out[j].get(i) and (i==j or v<=0)for i,r in enumerate(out)for j,v in r.items())
 return out
def witness(k,tau,retain):
 rs=rows(k,tau,retain);G=groups[k];ii=[];jj=[];vv=[]
 for i,r in enumerate(rs):
  for j,v in r.items():ii.append(i);jj.append(j);vv.append(v/S)
 M=coo_matrix((vv,(ii,jj)),shape=(len(G),len(G))).tocsr()
 e=np.linalg.eigvalsh(M.toarray())[0]if len(G)<10 else eigsh(M,k=1,which='SA',tol=1e-10,v0=np.ones(len(G)),return_eigenvectors=False)[0]
 lam=math.floor(e*S)-1000;tries=[]
 for attempt in range(5):
  y=spsolve(M-(lam/S)*eye(len(G),format='csr'),np.ones(len(G)))
  if np.all(np.isfinite(y)) and np.all(y>0):
   w=[max(1,round(float(v/max(y))*10**12))for v in y];R=[sum(v*w[j]for j,v in r.items())-lam*w[i]for i,r in enumerate(rs)]
   tries.append([lam,min(R)])
   if min(R)>0:break
  else:tries.append([lam,'not positive'])
  lam-=10**(attempt+4)
 else:raise ValueError('strict positive vector failed')
 return dict(lam=lam,w=w,margin=min(R),size=len(G),tries=tries)
def local(tau,retain,early=None):
 out={}if early is None else {'6':early}
 for k in sorted(groups):
  if str(k)not in out:out[str(k)]=witness(k,tau,retain)
  guard('local')
 assert len(out)==13 and sum(x['size']for x in out.values())==4096
 return dict(local_min=min(x['lam']for x in out.values()),witness=out)
# Complex exact Schur and inertia via Hermitian congruence.
def inertia3(H):
 H=[list(row)for row in H];n=len(H);negcount=0;receipt=[]
 while n:
  assert all(H[i][j]==conj(H[j][i])for i in range(n)for j in range(n))
  d=next((i for i in range(n)if H[i][i]!=Z),None)
  if d is not None:
   p=H[d][d][0];assert p;negcount+=int(p<0);receipt.append(['1x1',str(p),d])
   ids=[i for i in range(n)if i!=d];H=[[sub(H[i][j],sc(mul(H[i][d],H[d][j]),1/p))for j in ids]for i in ids]
  else:
   pair=next(((i,j)for i in range(n)for j in range(i+1,n)if H[i][j]!=Z),None)
   if pair is None:receipt.append(['zero',n]);break
   i,j=pair;a=H[i][j];negcount+=1;receipt.append(['2x2',ser(a),i,j,str(-abs2(a))])
   ids=[b for b in range(n)if b not in (i,j)]
   # inverse of [[0,a],[a*,0]] is [[0,1/a*],[1/a,0]]
   H=[[sub(H[b][c],add(div(mul(H[b][i],H[j][c]),conj(a)),div(mul(H[b][j],H[i][c]),a)))for c in ids]for b in ids]
  n=len(H)
 return negcount,receipt
# Free matrix physical Hloc+mu with residual all complex components.
def blocks(R):
 out=[]
 for s,(h,fam)in enumerate(channels):
  hh=[[add(h[i][j],(MU[i],F(0)))if i==j else h[i][j]for j in range(3)]for i in range(3)]
  es=[];vs=[]
  for a,r in enumerate(fam):
   for j,(e,v)in enumerate(r):
    es.append(e);vs.append([sub(v[b],R[s][a][j][b])for b in range(3)])
  out.append((hh,es,vs))
 return out
def inertias(B):
    # Immutable rank-one products; upper triangle only. No growing cache.
    P=[(h,es,[[(i,j,mul(v[i],conj(v[j]))) for i in range(3) for j in range(i,3) if v[i]!=Z and v[j]!=Z]for v in vs]) for h,es,vs in B]
    def per(s,t):
        h,es,prods=P[s]
        if t in es:return None
        M=[[sub(h[i][j],(t,F(0)))if i==j else h[i][j]for j in range(3)]for i in range(3)]
        for e,row in zip(es,prods):
            den=1/(e-t)
            for i,j,c in row:M[i][j]=sub(M[i][j],sc(c,den))
        for i in range(3):
            assert M[i][i][1]==0
            for j in range(i+1,3):M[j][i]=conj(M[i][j])
        q,p=inertia3(M);cnt=sum(e<t for e in es)
        return cnt+q,dict(bath_count=cnt,schur_neg=q,schur=[[ser(c)for c in row]for row in M],pivots=p)
    def both(t):
        a=per(0,t);b=per(1,t)
        if a is None or b is None:return None
        return a[0]+b[0],[a,b]
    return both
def proposals(B):
    out=[]
    for s,(h,es,vs)in enumerate(B):
        M=np.zeros((360,360),complex);M[:3,:3]=np.array([[cx(a)for a in row]for row in h])
        for j,(e,v)in enumerate(zip(es,vs),3):
            M[j,j]=float(e);M[:3,j]=[cx(c)for c in v];M[j,:3]=np.conj(M[:3,j])
        assert np.array_equal(M,M.conj().T)
        for i,x in enumerate(np.linalg.eigvalsh(M)):
            assert math.isfinite(x)
            out.append((float(x),s,i))
    assert len(out)==720
    return sorted(out)
def rankcheck(vals,both,stream,rows,stop):
    for i in range(len(rows),stop):
        x,s,j=vals[i];t=F(math.floor(x*S)-2,S)
        for n in range(1000):
            v=both(t)
            if v is not None and v[0]<=i:break
            stream.write(json.dumps(dict(status='rejected_tick',global_rank=i,t=str(t),reason='pole' if v is None else 'inertia',receipt=v),separators=(',',':'))+'\n')
            t-=F(1,S)
            guard('rank_repair')
        else:raise ValueError('global endpoint proposal failed')
        assert not rows or F(rows[-1][0])<=t
        stream.write(json.dumps(dict(status='accepted',global_rank=i,endpoint=str(t),block=s,local_rank=j,corrections=n,count=v[0],receipt=v[1]),separators=(',',':'))+'\n')
        rows.append([str(t),s,j,n,v[0]])
        guard('inertia')
        stream.flush()
        assert sum(p.stat().st_size for p in pathlib.Path('.').glob('*_ranks.jsonl.gz'))<=512*1024**2
    return rows
R0=[[[[Z]*3 for j in range(119)]for a in range(3)]for s in range(2)]
B0=blocks(R0);both0=inertias(B0);v0=proposals(B0)
tau0=[[[0]*3 for b in range(3)]for s in range(2)]
# Sole frozen candidate mapping. Every target r/reconstruction exact complex rational.
R=[];tau=[];mapping={}
for s,(h,fam)in enumerate(channels):
 R_s=[];tau_s=[[0]*3 for _ in range(3)]
 for a,row in enumerate(fam):
  knots=donor[a];es=[e for e,r in knots];r=[];m=[]
  for e,v in row:
   if e==0:
    w=v[a];rho=F(1);src='zero'
   else:
    j=bisect.bisect_right(es,e)
    if j==0:rho=knots[0][1];src='left'
    elif j==len(es):rho=knots[-1][1];src='right'
    else:
     x,y=knots[j-1];xx,yy=knots[j];rho=y+(yy-y)*(e-x)/(xx-x);src=[j-1,j]
    rho=max(F(0),min(F(1),rho));w=tuple(trunc(x*rho)for x in v[a])
   r.append(w);m.append(dict(e=str(e),V_main=ser(v[a]),rho=str(rho),r=ser(w),source=src))
  n=sum(abs2(x)for x in r);assert n>0
  cs=[]
  for b in range(3):
   c=(F(1),F(0))if b==a else sc(ssum(mul(v[b],conj(w))for (e,v),w in zip(row,r)),1/n)
   cs.append(c);q=abs2(c)*n;upper=ceilabs(q);assert F(upper*upper,S*S)>=q and (upper==0 or F((upper-1)**2,S*S)<q)
   tau_s[b][a]=upper
  RR=[[mul(c,w)for c in cs]for w in r];R_s.append(RR)
  for b in range(3):
   if b!=a:assert ssum(mul(sub(v[b],z[b]),conj(w))for (e,v),z,w in zip(row,RR,r))==Z
  for (e,v),rr in zip(row,RR):assert all(add(sub(z,w),w)==z for z,w in zip(v,rr))
  mapping[f'{s},{a}']=dict(knots=[[str(e),str(y)]for e,y in knots],rows=m,norm2=str(n),c=[ser(c)for c in cs],R=[[ser(c)for c in rr]for rr in RR])
 R.append(R_s);tau.append(tau_s)
freeze('mapping.json',dict(mu=list(map(str,MU)),mapping=mapping,tau=tau))
BB=blocks(R);both=inertias(BB);vals=proposals(BB)
freeze('proposal_float.json',{'scalar':[(float.hex(x),s,j)for x,s,j in v0],'transfer':[(float.hex(x),s,j)for x,s,j in vals]})
F0=[];FF=[]
with gzip.open('scalar_ranks.jsonl.gz','wt',compresslevel=1) as g0, gzip.open('transfer_ranks.jsonl.gz','wt',compresslevel=1) as g1:
    t=time.monotonic();rankcheck(v0,both0,g0,F0,16);dt0=time.monotonic()-t
    t=time.monotonic();rankcheck(vals,both,g1,FF,16);dt1=time.monotonic()-t
    t=time.monotonic();w0=witness(6,tau0,True);lt0=time.monotonic()-t
    t=time.monotonic();w1=witness(6,tau,True);lt1=time.monotonic()-t
    freeze('local_pilots.json',dict(scalar=w0,transfer=w1))
    forecast=time.monotonic()-T+2*((dt0+dt1)/16*(720-16)+(lt0+lt1)/924*(2*4096-924))+120
    freeze('preflight.json',dict(first16_scalar=dt0,first16_transfer=dt1,largest_local924_scalar=lt0,largest_local924_transfer=lt1,remaining_per_class=704,forecast=forecast,rank_archive_bytes=sum(p.stat().st_size for p in pathlib.Path('.').glob('*_ranks.jsonl.gz'))))
    print('PREFLIGHT',forecast,flush=True);assert forecast<1650
    rankcheck(v0,both0,g0,F0,720)
    print('SCALAR RANKS PASS',flush=True)
    rankcheck(vals,both,g1,FF,720)
    print('TRANSFER RANKS PASS',flush=True)
assert len(F0)==len(FF)==720
L0r=local(tau0,False);L0t=local(tau0,True,w0)
freeze('scalar_receipts.json',dict(rank=F0,row=L0r,retained=L0t,full_rank_receipt_sha256=sha(pathlib.Path('scalar_ranks.jsonl.gz'))))
Lr=local(tau,False);Lt=local(tau,True,w1)
freeze('candidate_receipts.json',dict(rank=FF,row=Lr,retained=Lt,full_rank_receipt_sha256=sha(pathlib.Path('transfer_ranks.jsonl.gz'))))
def total(rank,loc):
 e=[F(x[0])for x in rank];assert sorted(e)==e and len(e)==720
 x=F(loc['local_min'],S)-F(1,10**10)
 return [x+sum(min(t,0)for t in e),x+sum(e[:438])]
tot={k:total(r,l)for k,r,l in [('scalar_row',F0,L0r),('scalar_retained',F0,L0t),('candidate_row',FF,Lr),('candidate_retained',FF,Lt)]}
gain=[tot['candidate_retained'][i]-max(tot['scalar_row'][i],tot['scalar_retained'][i])for i in (0,1)]
deficit=[NOM-x for x in tot['candidate_retained']];material=[g>=1 and 0<=d<=4 for g,d in zip(gain,deficit)]
res=dict(totals={k:list(map(str,v))for k,v in tot.items()},gains=list(map(str,gain)),nominal_deficits=list(map(str,deficit)),material=material,nominal=str(NOM),conditional_N=438,scope=['all-Fock','conditional fixed N438'],source=PIN['TB-DMFT-SOC_119.h5'],donor=PIN['donor_retained19.b64'],reservation='4b9508c101342f56dde5b2c2d584271bcb9ad613',audit='64d97e29260ebf765464c005ccb1f478cccad197cd0c1e42c8f575b1251584f7',time_s=time.monotonic()-T,rss_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
freeze('result.json',res);print('RESULT',json.dumps(res),flush=True)
