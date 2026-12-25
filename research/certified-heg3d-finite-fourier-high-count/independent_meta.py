from fractions import Fraction as F
from collections import Counter
import json,hashlib
from pathlib import Path
read=lambda p:json.loads(Path(p).read_text())
D=read('proposals.json'); S=read('sources.json'); A=read('anchor'); O=read('previous'); T=read('old_receipt')
ids=[i for i,c in D['a']]; C=dict(D['a']); sx={x['id']:x for x in S};ax={x['id']:x for x in A if 'id'in x}
assert len(ids)==len(set(ids))==len(S)==len(ax)==190 and set(ids)==set(sx)==set(ax)
pin='8f93cdc52874c5da118c520485f6ce9b5d2eda16'
receipt={(x['id'],x['ref']):x for x in T}
assert len(receipt)==380
for i in ids:
 s=sx[i];a=ax[i];p=s['params'];parts=i.split('/')[1].split('_')
 assert C[i]==a['c'] and s['sha']==s['pin']==a['sha']
 assert s['boundary']=='P' and p['twist']=='Gamma' and p['N_up']+p['N_dn']==s['N']
 assert F(str(p['rs']))==F(a['rs'])
 for ref in (None,pin):
  x=receipt[i,ref];assert x['match'] and x['sha']==s['sha']
 # lattice prefix and N after it on ordinary cubic IDs; rectangular ignored.
 if s['lattice'] in ('sc','bcc','fcc'):
  assert parts[0]==s['lattice'] and int(parts[1])==s['N']
old={(i,F(r),F(m)):F(v) for i,r,m,kind,v in O}
assert len(old)==len(O)==107
dold={(ids[i],F(r),F(m)):F(v) for i,r,m,v in D['o']}
assert dold==old
P={}
for i,R,M,K,m,sig,kind in D['p']:
 key=(ids[i],F(R),F(M));assert key not in P
 P[key]=(K,m,F(sig),kind)
N=[]
for j in range(1,8):N+=read(f'numeric_positive{j}.json')
num={}
for x in N:
 key=(x['id'],F(str(x['R'])),F(str(x['M'])));assert key not in num
 num[key]=x
assert len(num)==1261
oldg=lambda k:k[1] in (2,3,4,5,6,8) and k[2] in (2,3,4,5,6,8)
assert set(k for k in num if oldg(k))==set(k for k,v in P.items() if v[-1]==0)
off={}
for k,x in num.items():
 assert x['cap']<x['baseline'] and x['baseline']>0
 assert abs(x['baseline']-float(min(F(k[1]**3,x['K']),old.get(k,F(1)))))<1e-14
 if not oldg(k):
  score=x['cap']/x['baseline']
  if score<=.5 and (k[0] not in off or score<off[k[0]][0]):off[k[0]]=(score,k)
print('selected off',len(off),'selected',len(P))
assert set(k for score,k in off.values())==set(k for k,v in P.items() if v[-1]==1)
for k,(K,m,sig,kind) in P.items():
 x=num[k]
 assert (x['K'],x['m'],F(str(x['sig'])))==(K,m,sig)
rows=[]
for j in range(1,9):rows+=read(f'rows{j}.json')
assert len(rows)==len(P)==743
assert hashlib.sha256(json.dumps(rows,separators=(',',':')).encode()).hexdigest()=='691d946016e066a4ee1d8c0fbb4ed4674693539a89058d3986d0f3a70982c923'
for r in rows:
 key=(r['id'],F(r['R']),F(r['M']));assert key in P
 K,m,sig,kind=P[key]
 assert (r['K'],r['m'],F(r['sigma']))==(K,m,sig)
 baseline=min(F(key[1]**3,K),old.get(key,F(1)))
 assert F(r['baseline'])==baseline and F(r['bound'])<baseline and r['strict']
 assert r['prior']==(key in old)
print('380 prior official pin/live receipts, 190 exact c anchors, all107 prior endpoints; all1261 unique numerical gains; selection595 old-grid +148 strongest off-grid, 518 unselected. Exact all743 strict across',len(set(r['id'] for r in rows)),'IDs; prior strict',sum(r['prior'] for r in rows))
