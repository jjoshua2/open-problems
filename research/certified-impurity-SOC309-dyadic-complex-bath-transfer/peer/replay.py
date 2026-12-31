import os,time,resource,shutil,hashlib,json,math,struct,ast,itertools,bisect
from fractions import Fraction as F
from pathlib import Path
from decimal import Decimal
import numpy as np
from scipy.sparse import coo_matrix,eye
from scipy.sparse.linalg import eigsh,spsolve
from parser import parse_hdf
T=time.monotonic();I=Path('inputs');S=10**9;Q=2**96
Z=(F(0),F(0)); MU=[F(56611663,10**7), F(57053295,10**7),F(57053295,10**7)]
def dump(n,v):Path(n).write_text(json.dumps(v,sort_keys=True,default=str,separators=(',',':'))+'\n')
def gh(p):
 b=p.read_bytes();return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def guard():
 assert time.monotonic()-T<2700 and resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<2048*1024
 assert int(next(x.split()[1]for x in open('/proc/meminfo')if x.startswith('MemAvailable:')))>=1572864
 assert shutil.disk_usage('.').free>=1024**3
assert len(os.sched_getaffinity(0))<=2 and int(next(x.split()[1]for x in open('/proc/meminfo')if x.startswith('MemAvailable:')))>=3145728
pins={'TB-DMFT-SOC_309.h5':'b729dff9519f5ebbec587a82fecfaba54d26cabd','TB-DMFT-SOC_309.json':'4ec9c03088c78251e6106d00ee0223dd1de6bf20','TB-DMFT-SOC_309.py':'a6ed7316b83796322fcf79742e465a4102667685','TB-DMFT_19.h5':'35e82a35b607e9630926dc07e8d9d70ec9b6779a','donor_INDEPENDENT_AUDIT.md':'50b6a2fbdad3219f21eb41011a08d17e3793c53c','donor_README.md':'481efe731c6301256c005253377344fead0255d2','donor_generate.py':'e11222e791068bfb29b246455fbee1ae2175a18e','donor_parsed_hdf.json':'83658db9595ba500ea03caf96faad0daac37d6c2','donor_retained19.b64':'7e0178cca7df803bc23bd65b8dd37a2ad781b6d3','donor_verify.py':'63a630bfe3d09cd50c32818462acf0ac83572e6e','prior_parser.py':'cda55fdfd49f12121b2166fb407c21f76dc41330','vendor_README.md':'1c32d415f014e02c105ff0b9a3fe573286744a92'}
assert all(gh(I/k)==v for k,v in pins.items())
assert sha(I/'TB-DMFT-SOC_309.h5')=='7345a14b23c2e8cf2d0b2e89d92c436958a43a5cd2198f6e7be61427d70c6f27'
m=json.loads((I/'TB-DMFT-SOC_309.json').read_text(),parse_float=Decimal)
assert (m['instance_id'],m['model'],m['lattice'],m['n_sites'])==('Impurity/TB-DMFT-SOC_309','Impurity','TB-DMFT-SOC',309)
assert {r['dof'] for r in m['rows']}=={1128}
NOM=min(F(x['energy'])for x in m['rows']);assert NOM==F('-3351.757359219215')
assert all(x in (I/'TB-DMFT-SOC_309.py').read_text() for x in ('Nbath = 309','U = 2.3','J = 0.4','Up = U - 2.0 * J','withSOC = True','dd=False'))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[0],a[1]-b[1]
def conj(a):return a[0],-a[1]
def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def scale(a,k):return a[0]*k,a[1]*k
def norm(a):return a[0]*a[0]+a[1]*a[1]
def csum(seq):
 z=Z
 for v in seq:z=add(z,v)
 return z
def cfloat(a):return complex(float(a[0]),float(a[1]))
def cx(v):return [tuple(v[i:i+2])for i in range(0,len(v),2)]
def val(raw,path,shape):
 z=raw[path];assert z['class']==1 and z['width']==8 and z['shape']==shape
 return [F(struct.unpack('>d',bytes.fromhex(x))[0])for x in z['hex']]
raw=parse_hdf(I/'TB-DMFT-SOC_309.h5');dump('source-bits.json',raw)
assert raw['/e0/SpinOrbit']['class']==8 and raw['/e0/SpinOrbit']['width']==1 and raw['/e0/SpinOrbit']['shape']==[] and raw['/e0/SpinOrbit']['raw_hex']=='01'
for k in range(2):
 z=raw[f'/e0/gf_struct/{k}/1'];assert z['class']==0 and z['width']==8 and z['shape']==[] and int.from_bytes(bytes.fromhex(z['raw_hex']),'little' if z['order']==0 else 'big')==3
u,j,up=[val(raw,'/'+x,[])[0]for x in ('U','J','Up')];assert [u,j,up]==list(map(F,[2.3,.4,1.4999999999999998]))
ires=100*(max(abs(u-F(23,10)),abs(j-F(4,10)),abs(up-F(15,10)),abs(F(float(up)-float(j))-F(11,10)))+F(1,2**46));assert ires<F(2,10**12)
channels=[];terms=[];imag=F(0)
for s in ('ud_0','ud_1'):
 h=cx(val(raw,'/e0/hloc/'+s,[3,3,2]));assert all(h[3*i+j]==conj(h[3*j+i])for i in range(3)for j in range(3)if i!=j)
 imag+=sum(abs(h[4*i][1])for i in range(3))
 h=[[(h[3*i+j][0],F(0)) if i==j else h[3*i+j]for j in range(3)]for i in range(3)]
 terms.extend(z for row in h for z in row)
 fam=[]
 for a in range(3):
  prefix=f'/bath/bath/{s}/{a}/'; paths=[k for k in raw if k.startswith(prefix)]
  assert len(paths)==618 and {k[len(prefix):].split('/')[0]for k in paths}==set(map(str,range(309)))
  rows=[]
  for k in range(309):
   e=val(raw,prefix+str(k)+'/eps',[])[0]; v=cx(val(raw,prefix+str(k)+'/V',[3,2]));assert v[a]!=Z and sum(x!=Z for x in v)==3-a
   terms.append((e,F(0)));terms.extend(v*2);rows.append((e,v))
  assert len({e for e,v in rows})==309 and sum(e==0 for e,v in rows)==1
  fam.append(rows)
 channels.append((h,fam))
assert imag==F('17664293626932621/5192296858534827628530496329220096')
nonzero=[z for z in terms if z!=Z];assert len(nonzero)==9282 and min(map(norm,nonzero))>F(2,10**14)**2
dump('source-summary.json',dict(pins=pins,nonzero=len(nonzero),imag=imag,reserve=ires,omitted=0,all_paths=len(raw)))
# Authenticated donor independent dataset walker plus legacy verifier.
dr=parse_hdf(I/'TB-DMFT_19.h5');dump('donor-bits.json',dr)
legacy=next(x for x in json.loads((I/'donor_parsed_hdf.json').read_text())if x['name']=='TB-DMFT_19')
# direct legacy values compare in named integer order
dl={}
for spin in ('up','down'):
 h=val(dr,'/e0/hloc/'+spin,[3,3,2]); rows=[]
 for a in range(3):
  for k in range(19):
   root=f'/bath/bath/{spin}/{a}/{k}'
   e=val(dr,root+'/eps',[])[0];v=val(dr,root+'/V',[3,2]);assert all(v[x]==0 for x in range(6)if x!=2*a)
   rows.append((e,v))
 dl[spin]=(h,rows)
 assert [float(x)for x in h]==legacy['data'][spin][0][0]
 assert [(float(e),[float(x)for x in v])for e,v in rows]==[(r[0][0][0],r[1][0])for r in legacy['data'][spin][1]]
assert dl['up']==dl['down']
ns={'__name__':'donor_check'};exec((I/'donor_verify.py').read_text(),ns)
z=ns['read'](str(I/'donor_retained19.b64'));assert ns['verify'](legacy,z,True)==(F('-226.6234754581'),)*2
prop=list(map(F,z['proposal']));assert prop[:2]==MU[:2] and len(prop)==40
src=None
for a in ast.parse((I/'donor_generate.py').read_text()).body:
 if isinstance(a,ast.Assign)and any(isinstance(x,ast.Name)and x.id=='P'for x in a.targets):src=json.loads(ast.literal_eval(a.value.args[0]),parse_float=Decimal)[1]
assert list(map(F,src))==prop
knots=[]
for a in range(3):
 rr=prop[2:21]if a==0 else prop[21:40];rows=dl['up'][1][a*19:(a+1)*19]
 k=sorted((e,r/v[2*a])for (e,v),r in zip(rows,rr)if e!=0);assert len(k)==18 and all(x[0]<y[0]for x,y in zip(k,k[1:]));knots.append(k)
print('SOURCE/DONOR PASS',flush=True);guard()
# Local literal printed CAR (operator application right-to-left).
def action(x,ops):
 sg=1
 for i,b in reversed(ops):
  if bool((x>>i)&1)==b:return None
  sg*=(-1)**((x&((1<<i)-1)).bit_count());x^=1<<i
 return x,sg
def adj(ops):return [(i,not b)for i,b in reversed(ops)]
localgroups=[[x for x in range(4096)if x.bit_count()==k]for k in range(13)]
assert sum(map(len,localgroups))==4096 and len(localgroups[6])==924
SF=[];PH=[]
for a,b in itertools.product(range(3),repeat=2):
 op=[(2*a,True),(2*a+1,False),(2*b,False),(2*b+1,True)];SF.extend([op,adj(op)])
for a,b in itertools.combinations(range(3),2):
 op=[(2*a,True),(2*a+1,True),(2*b,False),(2*b+1,False)];PH.extend([op,adj(op)])
def make_rows(k,tau,retain):
 G=localgroups[k];idx={x:j for j,x in enumerate(G)};rows=[]
 for i,x in enumerate(G):
  n=[[(x>>(2*m+s))&1 for s in range(2)]for m in range(3)]
  d=23*sum(a*b for a,b in n)-8*sum(a+b==1 for a,b in n)
  for a,b in itertools.combinations(n,2):d+=15*(a[0]*b[1]+a[1]*b[0])+11*(a[0]*b[0]+a[1]*b[1])
  row={i:d*S//10-sum(int(MU[m]*S)*sum(n[m])for m in range(3))}
  terms={}
  for ops,coeff in [(SF,4*S//10),(PH,-4*S//10)]:
   cur={}
   for op in ops:
    z=action(x,op)
    if z:cur[z[0]]=cur.get(z[0],0)+z[1]*coeff
   if ops is SF:assert cur.pop(x,0)==-8*S//10*sum(a==[1,0]for a in n)
   elif x in cur:assert cur.pop(x)==0
   for y,v in cur.items():
    if v:terms[y]=terms.get(y,0)+abs(v)
  # Independently occupation-based checks of all nonzero SF/PH targets.
  chk={}
  for a,b in itertools.combinations(range(3),2):
   A,B=n[a],n[b];y=x^(3<<(2*a))^(3<<(2*b))
   if sum(A)==1 and A==B[::-1]:chk[y]=8*S//10
   elif A in ([0,0],[1,1]) and B in ([0,0],[1,1]) and A!=B:chk[y]=4*S//10
  assert terms==chk
  for y,v in terms.items():
   if retain:row[idx[y]]=row.get(idx[y],0)-v
   else:row[i]-=v
  for s,b,a in itertools.product(range(2),range(3),range(3)):
   imp=2*b+([0,1,1][b]!=s); bath=6+3*s+a
   hops=[z for op in ([(imp,True),(bath,False)],[(bath,True),(imp,False)]) if (z:=action(x,op))]
   assert len(hops)==int(((x>>imp)&1)!=((x>>bath)&1))
   if hops and tau[s][b][a]:
    y,sg=hops[0];assert y==x^(1<<imp)^(1<<bath)
    row[idx[y]]=row.get(idx[y],0)-tau[s][b][a]
  rows.append(row)
 assert all(v==rows[j].get(i)and(i==j or v<=0)for i,row in enumerate(rows)for j,v in row.items())
 return rows
def witness(k,tau,ret):
 rows=make_rows(k,tau,ret);B=len(rows)
 rr,cc,vv=zip(*[(i,j,v/S)for i,row in enumerate(rows)for j,v in row.items()])
 M=coo_matrix((vv,(rr,cc)),shape=(B,B)).tocsr()
 e=np.linalg.eigvalsh(M.toarray())[0]if B<10 else eigsh(M,k=1,which='SA',tol=1e-10,v0=np.ones(B),return_eigenvectors=False)[0]
 lam=math.floor(e*S)-1000
 for attempt in range(5):
  v=spsolve(M-(lam/S)*eye(B,format='csr'),np.ones(B))
  if np.all(np.isfinite(v))and np.all(v>0):
   w=[max(1,round(float(x/max(v))*10**12))for x in v];m=[sum(q*w[j]for j,q in row.items())-lam*w[i]for i,row in enumerate(rows)]
   if min(m)>0:return dict(lam=lam,w=w,minimum=min(m),size=B,attempt=attempt)
  lam-=10**(attempt+4)
 raise ValueError('strict local gate')
def local(tau,ret,pre=None):
 res={}if pre is None else {6:pre}
 for k in range(13):
  if k not in res:res[k]=witness(k,tau,ret)
  guard()
 return dict(minimum=min(v['lam']for v in res.values()),witness=res)
# Schur interval direct integer polynomial Descartes, independent of author congruence pivots.
pairs=[(i,j,c)for i in range(3)for j in range(i,3)for c in range(1 if i==j else 2)]
def interval(n,d):
 assert d
 if d<0:n,d=-n,-d
 x,r=divmod(n,d);return x,x+bool(r)
def factick(x):return interval(x.numerator*Q,x.denominator)
def negpoly(A):
 aa,bb,cc=(A[i][i][0]for i in range(3)); x,y,z=A[0][1],A[0][2],A[1][2]
 tr=aa+bb+cc; p2=aa*bb+aa*cc+bb*cc-norm(x)-norm(y)-norm(z)
 det=aa*bb*cc-aa*norm(z)-bb*norm(y)-cc*norm(x)+2*mul(mul(x,z),conj(y))[0]
 signs=[k>0 for k in (1,tr,p2,det)if k];return sum(a!=b for a,b in zip(signs,signs[1:])),[tr,p2,det]
def prepare(block):
 h,es,vs=block; out=[]
 for e,v in zip(es,vs):
  eN,eD=e.numerator,e.denominator
  outer=[mul(v[i],conj(v[j]))[c]for i,j,c in pairs]
  out.append((eN*S,eD,tuple((-z.numerator*eD*S*Q,z.denominator)if z else None for z in outer)))
 return (h,out)
def calc(pre,k):
 h,rows=pre;lo=[];hi=[];n=0
 for i,j,c in pairs:
  z=h[i][j][c]-(F(k,S)if i==j else 0);x,y=factick(z);lo.append(x);hi.append(y)
 for es,ed,cs in rows:
  sign=es-ed*k
  if not sign:return None
  n+=int(sign<0)
  for i,z in enumerate(cs):
   if z:
    a,b=interval(z[0],z[1]*sign);lo[i]+=a;hi[i]+=b
 A=[[[0,0]for _ in range(3)]for _ in range(3)]; width=[[0]*3 for _ in range(3)]
 for i,(a,b,c)in enumerate(pairs):
  assert lo[i]<=hi[i];A[a][b][c]=lo[i];A[b][a][c]=lo[i] if c==0 else -lo[i]
  width[a][b]+=hi[i]-lo[i]
  if a!=b:width[b][a]+=hi[i]-lo[i]
 rad=max(map(sum,width))
 for i in range(3):A[i][i][0]-=rad
 sc,poly=negpoly(A)
 return n+sc,dict(lo=lo,hi=hi,R=rad,bath_neg=n,schur_neg_upper=sc,poly=poly)
def block_data(R):
 out=[]
 for s,(h,fs)in enumerate(channels):
  hh=[[add(h[i][k],(MU[i],F(0)))if i==k else h[i][k]for k in range(3)]for i in range(3)]
  es=[];vs=[]
  for a,rows in enumerate(fs):
   for q,(e,v)in enumerate(rows):es.append(e);vs.append([sub(v[b],R[s][a][q][b])for b in range(3)])
  assert len(es)==927;out.append((hh,es,vs))
 return out
def ranks(B,path):
 pre=list(map(prepare,B)); eig=[]
 for h,es,vs in B:
  M=np.diag(np.array([0]*3+list(map(float,es)),complex));M[:3,:3]=[[cfloat(z)for z in row]for row in h]
  M[:3,3:]=np.array([[cfloat(z)for z in row]for row in vs]).T;M[3:,:3]=M[:3,3:].conj().T
  assert np.array_equal(M,M.conj().T); vv=np.linalg.eigvalsh(M);assert len(vv)==930 and np.all(np.isfinite(vv));eig.extend(math.floor(x*S)-2 for x in vv)
 eig.sort(); accepted=[None]*1860; attempts=0;at=1859;ff=open(path,'w')
 def step(n):
  nonlocal at,attempts
  for _ in range(n):
   k=min(eig[at],accepted[at+1])if at<1859 else eig[at]; rejected=[]
   while eig[at]-k<=1000:
    rr=[calc(p,k)for p in pre];attempts+=1
    if all(x is not None for x in rr)and sum(x[0]for x in rr)<=at:break
    rejected.append(k);k-=1
   else:raise ValueError('rank gate')
   accepted[at]=k;ff.write(json.dumps(dict(rank=at,proposed=eig[at],accepted=k,count=sum(x[0]for x in rr),blocks=[x[1]for x in rr],rejected=rejected))+'\n');at-=1
   if (1859-at)%16==0:ff.flush();guard()
  ff.flush()
 def finish():
  assert at==-1 and accepted==sorted(accepted);ff.close();return accepted,attempts
 return step,finish
R0=[[[[Z]*3 for _ in range(309)]for _ in range(3)]for _ in range(2)]
tau0=[[[0]*3 for _ in range(3)]for _ in range(2)]
# Resume exact frozen scalar control; failed peer assertion occurred before candidate ranks.
assert all(sha(Path(line.split()[1]))==line.split()[0]for line in Path('SCALAR.sha256').read_text().splitlines())
rr=[json.loads(x)for x in Path('scalar-ranks.jsonl').read_text().splitlines()]
assert len(rr)==1860 and [x['rank']for x in rr]==list(range(1859,-1,-1)) and all(x['count']<=x['rank']for x in rr)
e0=[x['accepted']for x in rr[::-1]];a0=sum(1+len(x['rejected'])for x in rr);assert e0==sorted(e0)
ll=json.loads(Path('scalar-local.json').read_text());l0r=ll['row'];l0t=ll['retained']
pf=json.loads(Path('preflight0.json').read_text());dt=pf['dt16'];lt=pf['lt']
print('FROZEN SCALAR REUSED',flush=True)
# Interpolation and extracted complex columns.
R=[];tau=[];maps={}
for s,(h,fams)in enumerate(channels):
 out=[];Taus=[[0]*3 for _ in range(3)]
 for a,rows in enumerate(fams):
  kk=knots[a];ee=[e for e,r in kk];rs=[]
  for e,v in rows:
   if e==0:r=v[a]
   else:
    j=bisect.bisect_left(ee,e)
    if j==0:f=kk[0][1]
    elif j==len(ee):f=kk[-1][1]
    else:
     x,y=kk[j-1];xx,yy=kk[j];f=(y*(xx-e)+yy*(e-x))/(xx-x)
    f=min(F(1),max(F(0),f));r=tuple(F(int(q*f*S),S)for q in v[a])
   rs.append(r)
  n=sum(map(norm,rs));assert n>0
  cs=[(F(1),F(0)) if b==a else scale(csum(mul(v[b],conj(r))for (e,v),r in zip(rows,rs)),1/n)for b in range(3)]
  assert cs[a]==(F(1),F(0))
  RR=[[mul(c,r)for c in cs]for r in rs]
  for b in range(3):
   if b!=a:assert csum(mul(sub(v[b],w[b]),conj(r))for (e,v),w,r in zip(rows,RR,rs))==Z
   z=norm(cs[b])*n*S*S;g=math.isqrt(z.numerator//z.denominator);g+=int(F(g*g)<z)
   assert F(g*g)>=z and (not g or F((g-1)**2)<z);Taus[b][a]=g
  for (e,v),r in zip(rows,RR):assert [add(sub(x,y),y)for x,y in zip(v,r)]==v
  out.append(RR);maps[f'{s},{a}']=dict(r=rs,c=cs,n=n,R=RR)
 R.append(out);tau.append(Taus)
dump('mapping.json',dict(maps=maps,tau=tau))
s1,f1=ranks(block_data(R),'candidate-ranks.jsonl');t=time.monotonic();s1(16);dt1=time.monotonic()-t
forecast=time.monotonic()-T+max(2*dt1/16,dt/16)*1844+2*lt/924*8192+180;dump('preflight1.json',dict(forecast=forecast,dt16=dt1));assert forecast<2400
s1(1844);e1,a1=f1();l1r=local(tau,False);l1t=local(tau,True);dump('candidate-local.json',dict(row=l1r,retained=l1t))
def total(e,l):
 f=[F(z,S)for z in e]; adj=F(l['minimum'],S)-F(1,10**10)
 return [adj+sum(min(x,0)for x in f),adj+sum(f[:1128])]
totals={k:total(e,l)for k,e,l in [('scalar_row',e0,l0r),('scalar_retained',e0,l0t),('candidate_row',e1,l1r),('candidate_retained',e1,l1t)]}
gains=[totals['candidate_retained'][i]-max(totals['scalar_row'][i],totals['scalar_retained'][i])for i in range(2)];deficits=[NOM-x for x in totals['candidate_retained']]
out=dict(totals=totals,gains=gains,nominal_deficits=deficits,material=[g>=1 and 0<=d<=6 for g,d in zip(gains,deficits)],rank_attempts=[a0,a1],conditional_N=1128,proof='PASS',seconds=time.monotonic()-T)
dump('result.json',out);print('FINAL',json.dumps(out,default=str),flush=True)
