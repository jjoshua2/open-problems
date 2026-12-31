import json,hashlib
from fractions import Fraction as F
from itertools import product
from pathlib import Path
a=Path('../hh_AP504_K5_ratio_author/inputs')
src=(a/'AP504-source.json').read_bytes();h=hashlib.sha1(f'blob {len(src)}\0'.encode()+src).hexdigest()
assert h=='5cf4cd1aa15d7e38030db8dc5e414417ed8ba16b'
L=504;Q=2*10**12
W=list(map(F,['1/10','1/4','3/10','1/4','1/10']));delta=list(map(F,['1/40','27/40','13/10','27/40','1/40']));T=list(map(F,['1/6','1/3','1/3','1/6']))
v=[F(1,5),F(3,10),F(3,10),F(1,5)];d=[F(1,20),F(13,10),F(13,10),F(1,20)]
for i in range(5):
 assert W[i]==((v[i] if i<4 else 0)+(v[i-1] if i>0 else 0))/2
 assert delta[i]==((d[i] if i<4 else 0)+(d[i-1] if i>0 else 0))/2
w=[F(0)]*L;u=w.copy();mu=w.copy();edges={};seam=0
for p in range(L):
 gauge=1
 for i in range(5):
  s=(p+i)%L;w[s]+=W[i];u[s]+=2*(F(16,5)*W[i]-delta[i]);mu[s]+=-F(16,5)*W[i]-delta[i]
  if i:
   prev=(p+i-1)%L;e=tuple(sorted((prev,s)));sg=-1 if e==(0,L-1) else 1;seam+=sg<0;ng=gauge*sg;assert gauge*sg*ng==1;gauge=ng;edges[e]=edges.get(e,F(0))+T[i-1]
assert w==[1]*L and u==[1]*L and mu==[F(-59,10)]*L and len(edges)==L and all(v==1 for v in edges.values()) and seam==4
# Previous authenticated exact tables as control; compare all 200 old row fields and all 1024 old costs.
maps={}
for s in ['22','23']:
 own={int(x.split()[0]):x.split() for x in Path(s+'/rows.tsv').read_text().splitlines()}
 old={int(x.split()[0]):x.split() for x in (a/f'prior-peer/{s}/rows.tsv').read_text().splitlines()}
 assert len(own)==len(old)==100 and own==old
 for x in Path(s+'/ratio.tsv').read_text().splitlines():
  e,up,dn,num,den,arg,tick,rows=map(int,x.split())
  assert (up,dn)==tuple(map(int,own[e][1:3])) and rows==100000 and 0<=arg<rows and den>0
  assert tick==num*Q//den and tick>=-574000000000
  maps[up,dn]=tick
assert len(maps)==200
priorA=[tuple(map(int,x.split())) for x in (a/'prior-author/global-costs.tsv').read_text().splitlines()]
priorB=[tuple(map(int,x.split())) for x in (a/'prior-peer/costs.tsv').read_text().splitlines()]
assert len(priorA)==len(priorB)==1024 and all((i,*v)==u for i,(u,v) in enumerate(zip(priorB,priorA)))
oldtarget=-575000000000;target=-574000000000
sel=0;costs=[]
for id,word in enumerate(product(range(4),repeat=5)):
 p=sum((x&1)<<j for j,x in enumerate(word));q=sum((x>>1)<<j for j,x in enumerate(word))
 nup,ndn=p.bit_count(),q.bit_count()
 a4,b4,c4=priorA[id]
 assert b4==(oldtarget if (nup,ndn) in [(2,2),(3,3)] else a4)
 assert c4==(target if (nup,ndn) in [(2,2),(3,3),(2,3),(3,2)] else a4)
 # Exact fixed PH and spin mappings, explicitly count words.
 if (nup,ndn)==(2,2) or (nup,ndn)==(2,3): value=maps[p,q];sel+=1
 elif (nup,ndn)==(3,3): value=maps[p^31,q^31];sel+=1
 elif (nup,ndn)==(3,2): value=maps[q,p];sel+=1
 else:value=a4
 assert value>=c4
 costs.append([id,a4,b4,c4,value])
assert sel==400
Path('costs.tsv').write_text(''.join('\t'.join(map(str,r))+'\n' for r in costs))
print('cover exact, source',h,'selected',sel,'all old matched')
