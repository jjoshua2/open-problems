"""Exact finite coverage: actual Pauli terms, clipped clusters and direct small-cell enclosures."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt
import csv,json,sys
import numpy as np
import clusters as c

def local_terms(p):
 out=Counter()
 for weight,desc in zip(p,c.D):
  for k,s,v in desc:out[k,tuple(sorted(s))]+=int(weight)*v
 return {k:v for k,v in out.items() if v}

def coverage(L,bc,h,p,q):
 assert L>=4 and bc in ('O','P');lt=local_terms(p);out=Counter();clips=Counter();span=range(L) if bc=='P' else range(-3,L)
 def site(x,y):return x*L+y
 for x,y in product(span,repeat=2):
  loc={}
  for i,(u,v) in enumerate(c.pos):
   a,b=x+u,y+v
   if bc=='P':loc[i]=site(a%L,b%L)
   elif 0<=a<L and 0<=b<L:loc[i]=site(a,b)
  assert len(loc)==len(set(loc.values()))
  if bc=='O':
   u={c.pos[i][0] for i in loc};v={c.pos[i][1] for i in loc};assert len(loc)==len(u)*len(v) and len(loc)>0;ab=tuple(sorted((len(u),len(v))));clips[ab]+=1
   # Every clip is a rectangular prefix/suffix; actual local positions are D4-equivalent to top-left reference.
   ref={c.idx[a,b] for a,b in product(range(ab[0]),range(ab[1]))};assert any({a[i] for i in ref}==set(loc) for a in c.D4)
  else:clips[4,4]+=1
  for (k,s),v in lt.items():
   if all(i in loc for i in s):out[k,tuple(sorted(loc[i] for i in s))]+=v
 expected=Counter()
 for x,y in product(range(L),repeat=2):
  i=site(x,y);expected['X',(i,)]=-12*h*q
  for dx,dy in [(1,0),(0,1)]:
   if bc=='P' or (x+dx<L and y+dy<L):
    j=site((x+dx)%L,(y+dy)%L);expected['Z',tuple(sorted((i,j)))]=-12*q
 assert {k:v for k,v in out.items() if v}==dict(expected),(L,bc,h)
 assert (len(expected)==(3*L*L if bc=='P' else L*L+2*L*(L-1)))
 if bc=='O':
  r={k:2 if k<4 else L-3 for k in range(1,5)};count=Counter()
  for a,b in product(range(1,5),repeat=2):count[tuple(sorted((a,b)))]+=r[a]*r[b]
  assert clips==count
 return clips

def direct_witnesses(inp):
 # exact small finite open physical Hamiltonian using the same integer row-sum proof, no local averaging.
 desc=[[('Z',(i,j),-1) for i,j in __import__('itertools').combinations(range(16),2) if sum(abs(a-b) for a,b in zip(c.pos[i],c.pos[j]))==1], [('X',(i,),-1) for i in range(16)]];cache={};rows=[]
 for d in sorted(inp['rows'],key=lambda x:x['id']):
  if not d['id'].startswith('TFIsing/square_') or d['n'] not in (9,16) or d['boundary']!='O':continue
  n=d['n'];L=isqrt(n);h=F(str(d['params']['h']));q=100000;assert (h*q).denominator==1;p=[q,int(h*q)]
  if L not in cache:cache[L]=c.make(L,L,descs=desc)
  sizes,A=cache[L];Q=c.mix(p,A);C,up,v=c.propose(Q,sizes);lo=F(C,q*c.SCALE);hi=up/q;print('DIRECT',d['id'],lo,hi,float(lo),float(hi-lo),flush=True)
  rows.append({'id':d['id'],'h':str(h),'L':L,'p':p,'q':q,'C':C,'up':str(up),'v':v})
 json.dump(rows,open('direct_witnesses.json','w'),separators=(',',':'));return rows

def replay_direct(rows):
 desc=[[('Z',(i,j),-1) for i,j in __import__('itertools').combinations(range(16),2) if sum(abs(a-b) for a,b in zip(c.pos[i],c.pos[j]))==1], [('X',(i,),-1) for i in range(16)]];cache={}
 for r in rows:
  L=r['L'];h=F(r['h']);q=r['q'];assert r['p']==[q,h*q]
  if L not in cache:cache[L]=c.make(L,L,descs=desc)
  ss,A=cache[L];C,up=c.exact_ratio(c.mix(r['p'],A),ss,r['v']);assert C==r['C'] and str(up)==r['up']

def transfer(inp,direct):
 wr=json.load(open('square_witnesses.json'));lookup={F(r['h']):r for r in wr};dlookup={r['id']:r for r in direct};rows=[]
 for d in sorted(inp['rows'],key=lambda x:x['id']):
  if not d['id'].startswith('TFIsing/square_'):continue
  n=d['n'];L=isqrt(n);assert L*L==n;bc=d['boundary'];h=F(str(d['params']['h']));exact=d['best'].get('exact');var=d['best'].get('variational');rec=exact or var;assert rec
  # All direct small O solved numerically only to propose exact lower AND Rayleigh upper.
  if d['id'] in dlookup:
   r=dlookup[d['id']];lo=F(r['C'],r['q']*c.SCALE);hi=F(r['up'])/r['q'];proof='direct finite rational PSD + Rayleigh';clipfloor='';pfloor=''
  else:
   r=lookup[h];q=r['q'];clips=coverage(L,bc,h,r['p'],q);lo=F(sum(num*r['clips'][f'{a}x{b}']['C'] for (a,b),num in clips.items()),12*q*c.SCALE);pfloor=F(n*r['clips']['4x4']['C'],12*q*c.SCALE);clipfloor=lo
   # O twirling by global spin flip and finite tiling ensures zero intertile ZZ expectation; therefore same P-cluster floor also valid.
   proof='periodic weighted local cluster' if bc=='P' else 'open clipped weighted local cluster'
   if bc=='O' and pfloor>lo:lo=pfloor;proof='open twirled finite P embedding'
   hi=None
  det=exact is not None and exact.get('sigma') is None
  rows.append({'id':d['id'],'n':n,'boundary':bc,'h':str(h),'pauli_total_lower':str(lo),'pauli_site_lower':str(lo/n),'pauli_total_upper':str(hi) if hi is not None else '', 'periodic_floor_total':str(pfloor),'clipped_floor_total':str(clipfloor),'proof':proof,'comparator_type':'existing deterministic exact calibration' if det else 'stochastic exact comparator' if exact else 'variational comparator', 'comparator_method':rec['method'],'comparator_total':rec['energy'],'comparator_sigma':rec['sigma'],'variational_total':var['energy'] if var else '', 'source_blob_sha':d['sha']})
  print(d['id'],float(lo/n),'comparator',rec['energy']/n,'gap',rec['energy']/n-float(lo/n),proof,flush=True)
 assert len(rows)==34
 with open('square_bounds.csv','w') as f:w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
 print('ROWS',len(rows),'direct',len(direct),'deterministic exact calibration',sum(x['comparator_type'].startswith('existing') for x in rows),'stochastic exact',sum(x['comparator_type'].startswith('stochastic') for x in rows),'variational',sum(x['comparator_type'].startswith('variational') for x in rows),flush=True)
if __name__=='__main__':
 inp=json.load(open('inputs.json'))
 if len(sys.argv)>1 and sys.argv[1]=='verify':direct=json.load(open('direct_witnesses.json'));replay_direct(direct)
 else:direct=direct_witnesses(inp)
 transfer(inp,direct)
