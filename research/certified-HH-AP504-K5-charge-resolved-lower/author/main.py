from pathlib import Path
from fractions import Fraction as F
from itertools import product
import os,resource,time,hashlib,subprocess,csv,json,shutil
P=Path(__file__).resolve().parent
I=P/'inputs';A=I/'prior-author';B=I/'prior-peer'
T=time.monotonic()
RES='4480dff340da834446430d9ba8c7fb1da7199422'
AUD='8bda8d1ed08b274fb604ea37a2b52c673418131cbd4e7475d2753aa6a8f6335c'
DES='7997a642d6ad2f51d4fe86195edcc4850a754bf06892a5f05d9cfb4fba1b7837'
PEERDES='2bb5cc95e4ba1fc441479d3e0d6d7ba22244fd509c73dbd3c26be3fd21a5298c'
Q=2*10**12;N=504
U=F('-3075.473613516649');OLD=F('-3118.248')
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb')as f:
  while b:=f.read(1<<20):h.update(b)
 return h.hexdigest()
def blob(p):
 b=p.read_bytes();return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
def mem():return int(next(x.split()[1]for x in open('/proc/meminfo')if x.startswith('MemAvailable:')))
def guard():assert mem()>=1048576 and time.monotonic()-T<850
def load(p):return json.loads(p.read_text())
def manifest(root,filename,qmap=False):
 for line in (root/filename).read_text().splitlines():
  h,p=line.split(maxsplit=1);p=p.removeprefix('./')
  obj=P/p if qmap and p.endswith('/q.bin') else root/p
  assert sha(obj)==h,(filename,p)
def run(cmd,out,err,env=None):
 guard();t=time.monotonic()
 with open(P/out,'w')as o,open(P/err,'w')as e:
  r=subprocess.run(cmd,cwd=P,stdout=o,stderr=e,env=env,timeout=max(1,850-(time.monotonic()-T)))
 assert r.returncode==0,(cmd,r.returncode)
 return time.monotonic()-t
def floor12(x):return F(x.numerator*10**12//x.denominator,10**12)
def main():
 os.sched_setaffinity(0,{2,3});resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2))
 assert mem()>=2621440 and shutil.disk_usage(P).free>=512*1024**2
 assert sha(P/'SHA256SUMS')==DES
 manifest(P,'SHA256SUMS');manifest(P,'SOURCE_PRELOCK.sha256');manifest(P,'INPUTS.sha256')
 assert sha(I/'author.part000')=='bb9dd61019ab5dbd2a0d0e15accc47f6d3eff7ba9ae6a6d01926d735f7a9378f'
 assert sha(I/'peer.part000')=='6099798d2e9d04f719f1d93e921c6bc396816107f118b357f3a6575fd5cc80b2'
 assert sha(A/'SHA256SUMS')=='9a5f86d82ee07af157b03c817931796558f45bb181470f847618092a84526476'
 assert sha(B/'SHA256SUMS')=='32fb07e2e3fe901d8b808fb831459038aea2a64728c94af7cea1d76e7cd74dcf'
 assert sha(B/'INDEPENDENT.sha256')=='1969036ce801f9ecd9686a7fB0AAA2e759898b04ca7b88f1a1fa3ed751235fa5'.lower()
 for d,h,c in [('22','e4ad8fcac8b0d9e8d69656abad7f4b5d4ea616e481ab893f37bfab5462d971aa','66ba95676d13fa5179c50c9bf35de35ab7195b35992b7ca095de39acf5d8b52c'),('23','9cd5e725279074b1006d042b68e23e176b9708eb32bbb532c2f9f05944b78aaa','6e3faba3bd2ece1ff32eb899b3abefb9022204d15631be7e7013cc6c903733db')]:
  assert sha(P/d/'q.bin')==h and sha(I/f'q-{d}.xz')==c
 manifest(A,'SHA256SUMS',True);manifest(B,'SHA256SUMS');manifest(B,'INDEPENDENT.sha256')
 src=A/'AP504-source.json'
 assert blob(src)=='5cf4cd1aa15d7e38030db8dc5e414417ed8ba16b'
 v=load(src);assert (v['model'],v['n_sites'],v['boundary'])==('HubbardHolstein',504,'A')
 assert all(v['params'][k]==x for k,x in [('t',1),('U',1),('w',5),('g',4),('N_up',252),('N_dn',252)])
 run(['g++','-O3','-std=c++17','-fopenmp','ratio.cpp','-o','ratio'],'compile-ratio.log','compile-ratio.err')
 run(['g++','-O3','-std=c++17','-fopenmp','global.cpp','-o','global'],'compile-global.log','compile-global.err')
 sectors={};times={}
 for d in ('22','23'):
  env=dict(os.environ,REMAINING_LOCAL=str(850-(time.monotonic()-T)))
  times[d]=run(['./ratio',d,str(P/d/'q.bin'),str(A/d/'rows.tsv')],f'{d}/ratios.tsv',f'{d}/run.log',env)
  peer={int(e):(int(up),int(dn),int(m),int(arg),int(bad),int(n))for e,up,dn,m,arg,bad,n in (line.split()for line in (B/d/'rows.tsv').read_text().splitlines())}
  rows=list(csv.DictReader((P/d/'ratios.tsv').open(),delimiter='\t'))
  assert len(rows)==100 and len(peer)==100
  table={}
  for x in rows:
   up,dn,e=int(x['up']),int(x['dn']),int(x['e']);assert peer[e]==(up,dn,int(x['minimum_margin']),int(x['margin_argmin']),0,40951)
   ratio=F(int(x['ratio_rr']),int(x['ratio_den']))
   tick=int(x['ratio_tick']);assert tick==ratio.numerator*Q//ratio.denominator and tick>=-574000000000
   assert 0<=int(x['ratio_argmin'])<100000 and int(x['bad'])==0 and int(x['rows'])==100000
   table[up,dn]=tick
  assert len(table)==100;sectors[d]=table
 # Recreate frozen cost arrays and single prospective candidate.
 tbl={tuple(x['word']):int(x['tick'])for x in load(A/'costs.json')if len(x['word'])==4}
 assert len(tbl)==256
 words=list(product(range(4),repeat=5));costs=[];selected={}
 prev=[tuple(map(int,x.split()))for x in (A/'global-costs.tsv').read_text().splitlines()]
 assert len(prev)==1024
 for w,oldrow in zip(words,prev):
  old=tbl[w[:4]]+tbl[w[1:]]
  u=sum((s&1)<<i for i,s in enumerate(w));d=sum((s>>1)<<i for i,s in enumerate(w))
  c=(u.bit_count(),d.bit_count())
  current=-575000000000 if c in ((2,2),(3,3))else old
  joint=-574000000000 if c in ((2,2),(3,3),(2,3),(3,2))else old
  if c==(2,2):new=sectors['22'][u,d]
  elif c==(3,3):new=sectors['22'][u^31,d^31]
  elif c==(2,3):new=sectors['23'][u,d]
  elif c==(3,2):new=sectors['23'][d,u]
  else:new=old
  assert (old,current,joint)==oldrow and new>=joint and abs(new)*N<2**62
  if c in ((2,2),(3,3),(2,3),(3,2)):selected[''.join(map(str,w))]=[u,d,list(c),new]
  costs.append((old,current,joint,new))
 assert len(selected)==400 and len(costs)==1024
 (P/'global-costs.tsv').write_text(''.join(' '.join(map(str,row))+'\n'for row in costs))
 (P/'word-map.json').write_text(json.dumps(selected,indent=2,sort_keys=True)+'\n')
 env=dict(os.environ,REMAINING_GLOBAL=str(850-(time.monotonic()-T)))
 times['global']=run(['./global'],'global.tsv','global.log',env)
 paths={}
 def literal(word,k):
  assert len(word)==N and set(word)<=set('0123')
  a=[int(x)for x in word]
  def idx(i):
   out=0
   for j in range(5):out=4*out+a[(i+j)%N]
   return out
  return sum(costs[idx(i)][k]for i in range(N)),sum(x&1 for x in a),sum(x>>1 for x in a)
 for line in (P/'global.tsv').read_text().splitlines():
  k,r,w=line.split();k,r=int(k),int(r);assert k not in paths
  score,nu,nd=literal(w,k);assert score==r
  alt,au,ad=literal('03'*(N//2),k);assert au==ad==252 and alt>=r
  total=F(r,Q)-F(59,10)*N
  paths[k]={'raw':r,'witness':w,'counts':[nu,nd],'literal_alternating_raw':alt,'total':str(total),'per_site':str(total/N)}
 assert set(paths)=={0,1,2,3}
 assert [paths[k]['raw']for k in (0,1,2)]==[-291073717240992,-290400641217288,-289296000000000]
 assert F(paths[2]['total'])==OLD
 lower=F(paths[3]['total']);directed=floor12(lower);gain=directed-OLD
 assert lower>=OLD and directed>=OLD
 result={'reservation':RES,'audit':AUD,'design':DES,'review':PEERDES,'prior_lower':str(OLD),'prior_upper':str(U),
  'paths':paths,'new_lower_exact_diag':str(lower),'new_directed_lower':str(directed),'new_directed_per_site':str(floor12(lower/N)),
  'gain':str(gain),'gain_per_site':str(gain/N),'gap_width':str(U-directed),'material':gain>=F(252,1000),'strict':gain>0,
  'ratio_rows':20000000,'tail_axis_checks':10000000,'tail_simultaneous_rows':8190200,'CAR_edges':960,'selected_words':400,
  'elapsed_seconds':time.monotonic()-T,'peak_child_rss_kib':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,'times':times}
 (P/'result.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print('new directed lower',directed,'gain',gain,'material',result['material'],'relaxed counts',paths[3]['counts'],'elapsed',result['elapsed_seconds'],flush=True)
if __name__=='__main__':main()
