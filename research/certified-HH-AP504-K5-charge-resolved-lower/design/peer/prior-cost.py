import json,hashlib
from fractions import Fraction as F
from itertools import product
from pathlib import Path
p=Path('../hh5_targeted_ap504_design')
raw=(p/'AP504-source.json').read_bytes();h=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest();assert h=='5cf4cd1aa15d7e38030db8dc5e414417ed8ba16b'
x=json.loads(raw);L=x['n_sites'];assert L==504 and x['boundary']=='A' and x['params']==dict(t=1,U=1,w=5,g=4,spinless=False,N_up=252,N_dn=252)
W=list(map(F,['1/10','1/4','3/10','1/4','1/10']));delta=list(map(F,['1/40','27/40','13/10','27/40','1/40']));T=list(map(F,['1/6','1/3','1/3','1/6']))
oldW=list(map(F,['1/5','3/10','3/10','1/5']));oldD=list(map(F,['1/20','13/10','13/10','1/20']))
for i in range(5):
 assert W[i]==((oldW[i] if i<4 else 0)+(oldW[i-1] if i>0 else 0))/2
 assert delta[i]==((oldD[i] if i<4 else 0)+(oldD[i-1] if i>0 else 0))/2
assert T==[F(1,6),F(1,3),F(1,3),F(1,6)] and sum(T)==1
w=[F(0)]*L;u=w.copy();mu=w.copy();edges={};seam=0
for j in range(L):
 gauge=1
 for i in range(5):
  s=(j+i)%L;w[s]+=W[i];u[s]+=2*(F(16,5)*W[i]-delta[i]);mu[s]+=-F(16,5)*W[i]-delta[i]
  if i:
   prev=(j+i-1)%L;e=tuple(sorted((prev,s)));sg=-1 if e==(0,L-1) else 1;seam+=sg<0;ng=gauge*sg;assert gauge*sg*ng==1;gauge=ng;edges[e]=edges.get(e,F(0))+T[i-1]
assert w==[1]*L and u==[1]*L and mu==[F(-59,10)]*L and len(edges)==L and all(v==1 for v in edges.values()) and seam==4
# Parent own previously frozen exact costs are independent source; check design copied author equals.
prior=json.load(open('../hh4_conditioned_ap504_peer/local.json'))
a={tuple(z['word']):z['tick']for z in prior['costs']if z['k']==4}
b={tuple(z['word']):z['tick']for z in json.load(open(p/'costs.json'))if len(z['word'])==4};assert a==b
assert len(a)==256
Q=2*10**12;oldtarget=int(F(-23,80)*Q);target=int(F(-287,1000)*Q);assert F(oldtarget,Q)==F(-23,80) and F(target,Q)==F(-287,1000)
records=[];replace=0;replaceold=0;phchecks=0;spinchecks=0
with open('costs.tsv','w') as f:
 for word in product(range(4),repeat=5):
  old=a[word[:4]]+a[word[1:]];u=sum(x&1 for x in word);d=sum(x>>1 for x in word)
  ph=tuple(x^3 for x in word);assert (sum(x&1 for x in ph),sum(x>>1 for x in ph))==(5-u,5-d)
  sp=tuple(((x&1)<<1)+(x>>1)for x in word);assert (sum(x&1 for x in sp),sum(x>>1 for x in sp))==(d,u);phchecks+=1;spinchecks+=1
  isold=(u,d) in [(2,2),(3,3)];issector=(u,d) in [(2,2),(3,3),(2,3),(3,2)];current=oldtarget if isold else old;new=target if issector else old;replace+=issector;replaceold+=isold
  i=sum(x*4**(4-j)for j,x in enumerate(word));f.write(f'{i}\t{old}\t{current}\t{new}\n');records.append(dict(word=word,old=old,current=current,new=new,replaced=issector))
assert replace==400 and replaceold==200 and phchecks==spinchecks==1024
Path('geometry.json').write_text(json.dumps(dict(source=h,L=L,seam=seam,weights=True,edges=len(edges),replaced=replace,prior_replaced=replaceold,ph_checks=phchecks,spin_checks=spinchecks),indent=2)+'\n')
Path('costs.json').write_text(json.dumps(records,indent=2)+'\n')
