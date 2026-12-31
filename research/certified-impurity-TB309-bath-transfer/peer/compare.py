import replay as R
import gzip,hashlib,json,struct,os,resource,time
from fractions import Fraction as F
from pathlib import Path
P=Path('.');A=Path('../impurity_TB309_bath_transfer_author')
assert len(os.sched_getaffinity(0))==2 and resource.getrlimit(resource.RLIMIT_AS)[0]<=1536*1024**2
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):return json.loads(p.read_text())
def chk(p,h):
 assert sha(p)==h,(p,sha(p))
 for line in p.read_text().splitlines():
  x,n=line.split(maxsplit=1);assert sha(p.parent/n)==x,n
chk(P/'INDEPENDENT.sha256','10f03d5535b874a395eb6bef0cf4c8a31d053e7310ee965c7df267fad3db2aa6')
chk(A/'FINAL.sha256','75f327521dc7ae919e2aa6de3a57e06d23f629596b46f247eb84b2bb3aaa79c9')
chk(A/'AUTHOR.sha256','5bd9341f4f58e1a5f3be4be4a7e2379d19767d408e09c5cfc97e08c9a69a1bd5')
assert sha(A/'compact_rank_receipts.json')=='d26e68604457681f116a3e560c8059a3839604d6dac19106b6c2d292144b2585'
own=load(P/'independent-receipts.json');j=load(P/'independent-result.json');author=load(A/'result.json')
b=load(P/'hdf-bits.json');a=load(A/'source_receipt.json')
sourcecounts={}
for sp,key,guard in [('19','donor_paths','donor_guard'),('309','target_paths','source_guard')]:
 count=0
 for row in a[key]:
  if row[0]=='reserve':
   assert F(row[1])==F(b[guard]['interaction_reserve']) and F(row[2])==F(b[guard]['omission'])==0;continue
  path,shape,values,width,kind=row
  x=b[sp][path];assert x['shape']==shape and x['width']==width
  if kind=='float':assert x['hex']==[struct.pack('>d',float.fromhex(v)).hex()for v in values]
  else:assert kind=='enum' and values==0 and x['raw_hex']=='00'
  count+=1
 sourcecounts[sp]=count
print('source bits',sourcecounts,flush=True)
m=load(P/'interpolation.json');am=load(A/'interpolation.json')
mapped=0
for k in ('0','1'):
 assert [[F(x),F(y)]for x,y in m[k]['knots']]==[[F(x),F(y)]for x,y in am['mapping'][k]['knots']]
 assert len(m[k]['rows'])==len(am['mapping'][k]['rows'])==309
 for x,y in zip(m[k]['rows'],am['mapping'][k]['rows']):
  assert all(F(x[v])==F(y[v])for v in ('e','V','r','rho','residual'));mapped+=1
_,E,C=R.parse_hdf(P/'inputs/TB-DMFT_309.h5')
mu=[5661166300]*2+[5705329500]*4
assert [int(F(x)*R.S) if abs(F(x))<100 else int(F(x))for x in am['mu']]==mu
rr=[[F(z['r'])for z in m[k]['rows']]for k in ('0','1')]
bypair=dict(zip(C[1],rr[1]));rr.append([bypair[p]for p in C[2]])
assert R.tau_ticks(rr)==am['tau']
comp=load(A/'compact_rank_receipts.json');total={};rank_diff={};rank_recheck=0;local_rows=0;local_diffs={}
for mode,abase,rv in [('scalar','scalar',[[F(0)]*309]*3),('transfer','candidate',rr)]:
 oo=own[mode];ar=load(A/(abase+'_receipts.json'))
 assert sha(A/(mode+'_ranks.jsonl.gz'))==ar['rank_receipts_sha256']==comp[mode]['full_stream_sha256']
 assert sha(A/(abase+'_receipts.json'))==comp[mode]['local_receipt_sha256']
 # Build independent exact Schur cache from already frozen peer check receipts (not recompute candidate).
 cache={};pc=0
 with gzip.open(P/(mode+'-rank.jsonl.gz'),'rt')as f:
  for line in f:
   x=json.loads(line)
   if 'rank'not in x:continue
   t=F(x['endpoint'][0]);v=[(int(n),F(z),int(bath))for n,z,bath in x['receipt']]
   assert t not in cache or cache[t]==v
   cache[t]=v;pc+=1
 assert pc==1860
 ch=R.channels(E,C,mu,rv)
 author_rows=[];hashes={}
 with gzip.open(A/(mode+'_ranks.jsonl.gz'),'rt')as f:
  for line in f:
   x=json.loads(line)
   if x['status']!='accepted':continue
   row=x['endpoint'];t=F(row[0]);i=x['original_rank'];assert 0<=i<1860 and i not in hashes
   p=[(int(n),F(z),int(bath))for n,sign,z,bath in x['schur']]
   assert all(int(sign)==(1 if F(z)>0 else -1 if F(z)<0 else 0)for n,sign,z,bath in x['schur'])
   if t not in cache:
    v=[R.inertia(c,t)for c in ch];cache[t]=[(n,z,n-int(z<0))for n,z in v];rank_recheck+=1
   assert cache[t]==p and row[4]==2*sum(n for n,z,bath in p)<=i
   hashes[i]=(hashlib.sha256(line.encode()).hexdigest(),row)
   author_rows.append(row)
 assert len(author_rows)==1860
 author_rows.sort(key=lambda x:(F(x[0]),x[1],x[2],x[5]))
 assert author_rows==ar['rank'] and all(x[4]<=i for i,x in enumerate(author_rows))
 for i,r in enumerate(comp[mode]['rank_rows']):
  assert r['sorted_rank']==i and (r['full_exact_line_sha256'],r['endpoint'])==hashes[r['original_rank']] and r['endpoint']==author_rows[i]
 diffs=[]
 for i,(arow,prow)in enumerate(zip(author_rows,oo['rows'])):
  if F(arow[0])!=F(prow[0]):diffs.append({'rank':i,'author':arow,'peer':prow,'delta':str(F(arow[0])-F(prow[0]))})
 rank_diff[mode]=diffs
 e=[F(x[0])for x in author_rows];assert sorted(e)==e
 efree=[sum(min(v,0)for v in e),sum(e[:1208])]
 print(mode,'rank endpoints',len(author_rows),'tick differences',len(diffs),'sum grand',str(efree[0]-F(oo['free']['grand'])),'sum fixed',str(efree[1]-F(oo['free']['fixed'])),flush=True)
 for keep in (False,True):
  kind='retained' if keep else 'row';B,tr=R.blocks(mu,R.tau_ticks(rv),keep);minima=[]
  for chg,(G,rows)in B.items():
   x=ar[kind]['witness'][str(chg)]
   assert len(x['w'])==x['size']==len(G)==len(rows)
   y=[sum(v*x['w'][k]for k,v in q.items())-x['lam']*x['w'][i]for i,q in enumerate(rows)]
   assert all(type(w)is int and w>0 for w in x['w']) and y==x['all_margins'] and min(y)==x['margin']>0
   minima.append(x['lam']);local_rows+=len(rows)
   z=oo['local'][kind]['local']['witness'][str(chg)]
   if x['lam']!=z['lam']:local_diffs.setdefault(mode+'_'+kind,[]).append([str(chg),x['lam'],z['lam']])
  l=min(minima);assert l==ar[kind]['local_min']
  total[abase+'_'+kind]=[F(l,R.S)+v-R.reserve for v in efree]
  assert total[abase+'_'+kind]==list(map(F,author['totals'][abase+'_'+kind]))
  print(mode,kind,'all 4096 rows match author; local difference',l-oo['local'][kind]['local']['local_min'],flush=True)
gain=[total['candidate_retained'][i]-max(total['scalar_retained'][i],total['scalar_row'][i])for i in (0,1)]
nom=F(author['nominal']);deficit=[nom-x for x in total['candidate_retained']]
assert gain==list(map(F,author['gains'])) and deficit==list(map(F,author['nominal_deficits']))
assert [g>=1 and 0<=d<=4 for g,d in zip(gain,deficit)]==author['material']
R.save('comparison.json',dict(source_bits=sourcecounts,interpolation_entries=mapped,all_rank_endpoints=3720,author_endpoint_new_exact_checks=rank_recheck,tick_differences=rank_diff,all_local_author_rows=local_rows,local_proposal_differences=local_diffs,author_totals=total,author_gain=gain,author_nominal_deficit=deficit,author_material=author['material'],peer=j['scores'],elapsed=time.monotonic()-R.T0))
print('FULL exact author replay verified, differences',rank_diff,local_diffs,'gain',gain,flush=True)
