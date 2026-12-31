"""Single fixed actual AP504 all-ordinary-seam author; approved 25-context recurrence."""
import os,sys,time,resource,shutil,json,hashlib,base64,zlib,subprocess
from pathlib import Path
from fractions import Fraction as F
from itertools import product
T0=time.monotonic()
P=Path(__file__).resolve().parent
I=P/'inputs'
A=F(429,5000); OLD_U=F('-3072.993942104606')
RES='672ac9ad23f7c9cb50fa651cafc73a0bc0ab1456'
AUD='335a5c04c2fd175a569c67f5b7edfd1e19df80f7ca3567f037416482f225b62c'
DES='2cd66c2776a94e9b771af868e99e35e52710b45e116316ebb85199f820c78e15'
SRC='5cf4cd1aa15d7e38030db8dc5e414417ed8ba16b'
QSHA='df14d2fb0d4eeade7def63ebd748797d3a8fe55f0f687f5d90d93cbebb731538'
ZERO=F(0)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def blob(p):
 b=Path(p).read_bytes();return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
def mem():return int(next(x.split()[1] for x in open('/proc/meminfo') if x.startswith('MemAvailable:')))
def guard():
 assert mem()>=1048576 and resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<1536*1024
 assert time.monotonic()-T0<850
def j(v):
 if isinstance(v,F):return str(v)
 if isinstance(v,(list,tuple)):return [j(x) for x in v]
 if isinstance(v,dict):return {str(k):j(x) for k,x in v.items()}
 return v
def save(name,x):(P/name).write_text(json.dumps(j(x),indent=2,sort_keys=True)+'\n')
def load(p):return json.loads(Path(p).read_text())
def expbounds(x):
 p=t=F(1)
 for k in range(1,40):t*=x/k;p+=t
 return 1/(p+t*x/40/(1-x/41)),1/p
XX=expbounds(F(16,25))
def bounds(h):
 d,k=h
 return d+min(k*XX[0],k*XX[1]),d+max(k*XX[0],k*XX[1])
def ticks(x,up=False):
 n=x.numerator*10**12;d=x.denominator
 return F(-((-n)//d) if up else n//d,10**12)
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def scale(x,a):return tuple(a*b for b in x)
def inside(x,y):return F(y[0])<=x[0]<=x[1]<=F(y[1])
# Normalized leaf convention W(())=1; further node states are unnormalized.
# Context keys are (end=0:left,1:right, spin, delta).
sing=[(e,s,d) for e,s,d in product((0,1),(0,1),(-1,1))]
contexts=[()]+[(c,) for c in sing]+[(l,r) for l in sing if l[0]==0 for r in sing if r[0]==1]
def ck(c):return tuple(sorted(c))
def label(c):return ';'.join(','.join(map(str,q))for q in c) or 'bare'
def oldctx(c):return tuple((e*5,s,d)for e,s,d in c)
def bitop(e,i,d):
 if bool(e>>i&1)!=(d==-1):return None
 return e^(1<<i),(-1)**((e&((1<<i)-1)).bit_count())
def seq(e,ops):
 s=1
 for i,d in ops:
  z=bitop(e,i,d)
  if z is None:return None
  e,zs=z;s*=zs
 return e,s
def global_ops(c):return [(s*2+(0 if e==0 else 5),d)for e,s,d in c] # left child 0..3 and right child 4..7; right outer site on index5
def toycar():
 # Four orbitals per child, 2 sites per spin. All masks, all contexts, all transfers.
 # In global bit ordering, physical C maps left outer=0/right outer=5.
 count=nonzero=0;signs={}
 for c in contexts:
  C=global_ops(c)
  for spin,d in product((0,1),(-1,1)):
   ia=1+2*spin;ib=4+2*spin
   K=[(ib,-1),(ia,1)] if d==1 else [(ia,-1),(ib,1)]
   ca=ck(tuple(q for q in c if q[0]==0)+((1,spin,d),))
   cb=ck(tuple(q for q in c if q[0]==1)+((0,spin,-d),))
   la=[(e+2*s,z)for e,s,z in ca];lb=[(e+2*s,z)for e,s,z in cb]
   for full in range(256):
    u=seq(full,K+C);v=seq(full,C+K)
    assert u==v;count+=1
    l=seq(full&15,la);r=seq(full>>4,lb)
    assert bool(u)==bool(l and r)
    if u:
     assert u[0]==(l[0]|r[0]<<4)
     # Relative sign constant within each pair of original fixed child species charge labels.
     q=tuple(((full>>shift)&3).bit_count()for shift in (0,2,4,6))
     tag=(label(c),spin,d,q)
     s=u[1]*l[1]*r[1]
     assert signs.setdefault(tag,s)==s;nonzero+=1
 assert count==25*4*256
 return dict(checks=count,nonzero=nonzero,constant_sign_classes=len(signs))
def completeness(table):
 assert len(table)==25 and table[()][0]>0 and all(v[0]>=0 for v in table.values())
 for e,s in product((0,1),(0,1)):
  assert table[((e,s,-1),)][0]+table[((e,s,1),)][0]==table[()][0]
  for c in sing:
   if c[0]==e:continue
   assert sum(table[ck((c,(e,s,d)))][0]for d in (-1,1))==table[(c,)][0]
def validate_a(a):assert a==F(429,5000)
def flow(f):
 return [f[0]]+[tuple(b-a for a,b in zip(f[i-1],f[i])) for i in range(1,len(f))]+[tuple(-v for v in f[-1])]
def inverse_flow(q):
 v=(0,0);f=[]
 for z in q[:-1]:
  v=add(v,z);f.append(v)
 assert add(v,q[-1])==(0,0)
 return f
def wrap_controls():
 labels=[(0,0),(1,0),(-1,0),(0,1),(0,-1)]
 count=0
 for n in (1,2,3):
  fs=list(product(labels,repeat=n))
  assert len({tuple(flow(f))for f in fs})==len(fs)
  assert all(inverse_flow(flow(f))==list(f)for f in fs)
  for shift in labels[1:]:
   delta=[shift]+[(0,0)]*(n-1)+[tuple(-v for v in shift)]
   matched=[(f,g)for f in fs for g in fs if [tuple(b-a for a,b in zip(qa,qb))for qa,qb in zip(flow(f),flow(g))]==delta]
   assert len(matched)==2**n
   assert all(sum(z!=(0,0)for z in f)+sum(z!=(0,0)for z in g)==n for f,g in matched)
   count+=len(matched)
 for shift in labels[1:]:
  pairs=[(a,b)for a in labels for b in labels if tuple(y-x for x,y in zip(a,b))==shift]
  assert len(pairs)==2 and all((a==(0,0))!=(b==(0,0))for a,b in pairs)
  delta=[shift]+[(0,0)]*19+[tuple(-v for v in shift)]
  assert inverse_flow(delta)==[shift]*20
 return dict(short_matched_pairs=count,labels=labels,per_edge_pairs=2,edges=20,ordered_pairs_each_wrap_hop=2**20)
def assertgeometry(joins):
 assert sorted(joins)==list(range(1,84)) and len(joins)==83
def reject(fn):
 try:fn()
 except AssertionError:return True
 raise AssertionError('negative control unexpectedly passed')
def main():
 os.sched_setaffinity(0,{2,3});resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2))
 assert mem()>=2621440 and shutil.disk_usage(P).free>=512*1024**2
 assert sha(P/'SHA256SUMS')==DES
 subprocess.run(['sha256sum','-c','SHA256SUMS'],cwd=P,check=True)
 subprocess.run(['sha256sum','-c','INPUTS.sha256'],cwd=P,check=True)
 assert sha(P/'OLD_AUTHOR.sha256')=='c610e90dadd7959e67f8299dc46e08d657d0cefc78cbbff4e9396739c9865884'
 assert sha(P/'OLD_PEER.sha256')=='057f21d1977fee9ea8f3d5d38fd44b75fd670ab0114e25d4b30067396f79c055'
 assert sha(I/'block-contractions.json')=='cfa3128cd5f553ec4e196eed9fab0d53abe415e7a7a384f32b9b1dd69fdbc89a'
 assert sha(I/'result.json')=='4094ff7b6d627eacfad3a4905157ace8f99b7d476285276c48105791e2523dcf'
 assert sha(I/'peer_result.json')=='e0e27bef424a3ba58d3387c29e81cbabcc7128c8491633c5bb5cc20978761b24'
 assert sha(I/'global-car.json')=='0ec209921ff1ff321ff820217f203c386501bcacc82e4829a814597d2f9e911b'
 assert blob(I/'prior/official1.json')==SRC
 src=load(I/'prior/official1.json')
 assert (src['model'],src['n_sites'],src['boundary'])==('HubbardHolstein',504,'A')
 assert all(src['params'][key]==v for key,v in [('t',1),('U',1),('w',5),('g',4),('N_up',252),('N_dn',252)])
 arc=next(x for x in json.loads(''.join((I/f'prior/witness{i}.part').read_text()for i in range(1,6)))if x['L']==6)
 assert arc['n']==84000 and arc['K']==4 and sha(I/'q.bin')==QSHA
 raw=zlib.decompress(base64.b64decode(arc['armor']))
 assert hashlib.sha256(raw).hexdigest()==QSHA and raw==(I/'q.bin').read_bytes()
 old=load(I/'result.json');peer=load(I/'peer_result.json')
 norm=int(old['original_norm']);assert norm==int(peer['original_norm'])
 assert F(old['directed_total'][1])==OLD_U and F(old['a'])==A
 prior={tuple(map(tuple,x['context'])):x for x in load(I/'block-contractions.json')}
 table={}
 for c in contexts:
  o=prior[oldctx(c)]
  k=';'.join(','.join(map(str,x))for x in oldctx(c))or'bare'
  p=peer['contexts'][k]
  for a,b in [('diag5','diag5'),('linear5','linear5'),('norm_ch','norm_ch'),('weight','weight'),('n_masks','states')]:assert F(o[a])==F(p[b]),(c,a)
  assert int(o['hop_scaled'])*2==int(p['hop_directed']) and o['terms']*2==p['terms_directed']
  assert o['electronic_hops']*2==p['electronic_hops']
  w=F(o['norm_ch'],norm);h=(F(o['diag5'],5*norm),F(-2*o['hop_scaled'],o['den']*norm))
  assert w==F(o['weight']) and bounds(h)==tuple(map(F,o['energy']))
  assert inside(tuple(map(F,(p['energy_lower'],p['energy_upper']))),o['energy'])
  table[c]=(w,h)
 completeness(table);assert table[()][0]==1
 assert inside(bounds(table[()][1]),old['original_E'])
 validate_a(A)
 toy=toycar();wrap=wrap_controls()
 car=load(I/'global-car.json')
 assert len(car)==32 and sum(x['checked']for x in car)==5120000 and all(abs(x['relative_sign'])==1 for x in car)
 # Exact structural recurrence cached by pair of subtree shape strings.
 cache={'L':table};cert={'L':{'leaves':1,'table':{label(c):v for c,v in table.items()}}}
 def join(left,right):
  key='('+left+right+')'
  if key in cache:return key
  guard();lt,rt=cache[left],cache[right]
  ct={};rows={}
  for c in contexts:
   l0=tuple(q for q in c if q[0]==0);r0=tuple(q for q in c if q[0]==1)
   def fact(l,r):
    w,h=lt[l];v,g=rt[r]
    return w*v,add(scale(h,v),scale(g,w))
   base=fact(l0,r0);branches=[]
   for s,d in product((0,1),(-1,1)):
    l=ck(l0+((1,s,d),));r=ck(r0+((0,s,-d),))
    v,g=fact(l,r);branches.append((s,d,label(l),label(r),v,g))
   V=sum(x[4]for x in branches);G=(sum(x[5][0]for x in branches),sum(x[5][1]for x in branches))
   v=base[0]+A*A*V
   h=add(add(base[1],scale(G,A*A)),(-2*A*V,ZERO))
   ct[c]=(v,h);rows[label(c)]={'W':v,'H_affine':h,'V0G0':base,'branches':branches}
  completeness(ct)
  assert ct[()][0]>=lt[()][0]*rt[()][0]
  leaves=cert[left]['leaves']+cert[right]['leaves']
  cache[key]=ct;cert[key]={'leaves':leaves,'children':[left,right],'table':rows,
    'max_fraction_bits':max(max(x.numerator.bit_length(),x.denominator.bit_length())for w,h in ct.values()for x in (w,*h))}
  print('structural-node',leaves,'max-bits',cert[key]['max_fraction_bits'],flush=True)
  return key
 t=time.monotonic();pair=join('L','L');tile=join(pair,pair)
 timing=time.monotonic()-t
 def energy(k):
  w,h=cache[k][()];return bounds(scale(h,1/w))
 assert inside(energy(pair),old['first_seam']['energy'])
 assert cache[pair][()][0]==F(old['first_seam']['norm'])
 for o in old['pair_charges']:
  c=(tuple((o['context'][0]//5,*o['context'][1:])),)
  w,h=cache[pair][c];n=cache[pair][()][0]
  assert w/n==F(o['weight']) and inside(bounds(scale(h,1/n)),o['energy'])
 assert inside(energy(tile),old['tile'])
 oldtot=scale(energy(tile),21)
 assert inside(oldtot,old['total']) and ticks(oldtot[1],True)==OLD_U
 forecast=time.monotonic()-T0+2*timing*20+120
 save('preflight.json',{'old_pair_tile_seconds':timing,'forecast_seconds':forecast,'remaining_joins':20,'prior_endpoint':OLD_U})
 assert forecast<850
 # Full fixed geometry tree: old tile construction inside each of 21 tiles.
 joins=[];actual_nodes=[]
 def within(lo,n):
  if n==1:
   actual_nodes.append((lo,lo+1,'L'));return 'L'
  mid=n//2;l=within(lo,mid);r=within(lo+mid,n-mid)
  joins.append(lo+mid);k=join(l,r);actual_nodes.append((lo,lo+n,k));return k
 def full(lo,n):
  if n==1:return within(lo*4,4)
  mid=n//2;l=full(lo,mid);r=full(lo+mid,n-mid)
  joins.append((lo+mid)*4);k=join(l,r);actual_nodes.append((lo*4,(lo+n)*4,k));return k
 root=full(0,21)
 assertgeometry(joins)
 assert len(actual_nodes)==167 and cert[root]['leaves']==84
 assert cache[root][()][0]>=cache[tile][()][0]**21
 openval=energy(root);B=4*(2*A)**20
 enclosure=(openval[0]-B,openval[1]+B)
 directed=(ticks(enclosure[0]),ticks(enclosure[1],True))
 gain=OLD_U-directed[1]
 negative={'changed_a':reject(lambda:validate_a(A+F(1,5000))),
  'missing_seam':reject(lambda:assertgeometry(joins[:-1])),
  'zero_norm':reject(lambda:completeness({c:(ZERO,(ZERO,ZERO))for c in contexts})),
  'wrong_cut_flow':reject(lambda:assertflow())}
 def totals():return {'ordinary_original':420,'ordinary_new_and_prior_seams':83,'ordinary_total':503,'true_AP_wrap':1,'sites':504,'up':252,'dn':252}
 save('tree.json',{'fixed_split':'floor/ceil contiguous tiles','actual_nodes':actual_nodes,'joins':joins,'root':root,'tile':tile,'geometry':totals()})
 save('rational-tables.json',cert)
 save('controls.json',{'toy_CAR':toy,'original_prior_CAR_checks':5120000,'wrap':wrap,'negative':negative,
  'old_pair':energy(pair),'old_tile':energy(tile),'old_total':oldtot,'old_directed_upper':OLD_U,
  'old_author_sha':sha(P/'OLD_AUTHOR.sha256'),'old_peer_sha':sha(P/'OLD_PEER.sha256')})
 guard();save('result.json',{'reservation':RES,'audit':AUD,'design':DES,'source':SRC,'q_sha':QSHA,'a':A,
  'prior_upper':OLD_U,'root_weight':cache[root][()][0],'root_H_affine':cache[root][()][1],
  'x_interval':XX,'open_interval':openval,'wrap_absolute_bound':B,'physical_interval':enclosure,
  'directed_total':directed,'per_site_upper':ticks(enclosure[1]/504,True),'gain':gain,
  'material':gain>=1,'stretch':gain>=F(3,2),'strict':gain>0,
  'geometry':totals(),'structural_nodes':len(cert),'elapsed':time.monotonic()-T0,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss})
 print('directed total',*[str(x)for x in directed],'gain',gain,'wrap-bound',B,flush=True)
def assertflow():
 # Deliberately incorrect nonconstant flow for a physical wrap shift.
 assert inverse_flow([(1,0)]+[(0,0)]*19+[(-1,0)])==[(1,0)]*19+[(0,1)]
if __name__=='__main__':main()
