"""Independent finite folding audit of external #277352 ordinary SOS witness.
Not an original optimization; third-party coefficient payload intentionally excluded from publication.
"""
import external_lower_tmp as ref
import numpy as np
from itertools import product
from collections import Counter
from fractions import Fraction as F
import base64,lzma,json,sys

def canonical(k,L):
 if not k:return ()
 sites=[]
 while k:
  p=k&((1<<20)-1);k>>=20;sites.extend([p>>10,p&1023])
 xy=[]
 for v in sites:
  x=(v+22)//44;y=v-44*x;assert -21<=y<=21;xy.append((x%L,y%L))
 assert len(set(xy))==len(xy),xy
 # all D4 and translation images; choose an occupied site as origin (minimal lex first pair must start at 0,0).
 best=None
 for sw,sx,sy in product((False,True),(-1,1),(-1,1)):
  z=[(sx*(y if sw else x),sy*(x if sw else y)) for x,y in xy]
  for ox,oy in z:
   p=[((x-ox)%L,(y-oy)%L) for x,y in z];m=tuple(sorted(tuple(sorted((p[i],p[i+1]))) for i in range(0,len(p),2)))
   if best is None or m<best:best=m
 return best

def collect(totals,maps,g,coeff,L):
 groups={};changed=0
 for j,(k,*p) in enumerate(g):groups.setdefault(k,[]).append(j)
 for k,rows in groups.items():
  left=np.array([g[i][1:] for i in rows],dtype=np.int32);left0=left.copy();left=((left//22)%L)*L+left%22%L
  for l,cols in groups.items():
   right=np.array([g[i][1:] for i in cols],dtype=np.int32);right0=right.copy();right=((right//22)%L)*L+right%22%L
   # Within each physical monomial, the distinct sites must remain distinct.
   assert all(np.all(a[:,i]!=a[:,j]) for a in (left,right) for i in range(a.shape[1]) for j in range(i))
   block=coeff[np.ix_(rows,cols)];ii,jj=np.nonzero(block)
   if not len(ii):continue
   vals=block[ii,jj];sites=[a[ii] for a in left.T]+[a[jj] for a in right.T];old=[a[ii] for a in left0.T]+[a[jj] for a in right0.T]
   sig=np.zeros(len(ii),dtype=np.int32);orig=sig.copy()
   for i in range(left.shape[1]):
    for j in range(right.shape[1]):
     sig+=(sites[i]==sites[left.shape[1]+j])*((i+1)<<(2*j));orig+=(old[i]==old[left.shape[1]+j])*((i+1)<<(2*j))
   changed+=int(np.count_nonzero(sig!=orig))
   for code in np.unique(sig):
    ix=np.flatnonzero(sig==code);table=ref.product_table(k,l,int(code))
    for start in range(0,len(ix),60000):
     sel=ix[start:start+60000];p=[a[sel] for a in sites]
     for ids,m in table:
      ref.check(abs(m)<1024);ref.small(vals[sel],1<<48);ref.add_terms(totals,ref.matching_key([p[i] for i in ids],maps),m*vals[sel])
 return changed

def stationarity(totals,triples,multipliers,L,maps):
 # Recompute incident bonds on torus, not unwrapped patch. If a triple folds onto itself,
 # drop its zero identity altogether, preserving validity and charging resulting residual.
 skip=0
 for a,c in zip(triples,multipliers):
  p=[(x%L,y%L) for x,y in a]
  if len(set(p))!=3:skip+=1;continue
  b=[(x*L+y,z) for (x,y),z in zip(p,(1,2,3))];edges=set()
  for x,y in p:
   i=x*L+y
   for u,v in ((x+1,y),(x-1,y),(x,y+1),(x,y-1)):
    j=(u%L)*L+(v%L);edges.add(tuple(sorted((i,j))))
  res=Counter()
  for i,j in edges:
   for z in (1,2,3):ref.expand(res,[(i,z),(j,z)],b,1,int(c))
  for pairs,t in res.items():totals[int(ref.matching_key([i for e in pairs for i in e],maps))]+=t
 return skip

def audit(L):
 header,raw=lzma.decompress(base64.b85decode(ref.SOS)).split(b'\n',1);w,params,ranks,triples,multipliers,scales=json.loads(header);assert w==22
 raw=np.frombuffer(raw,np.uint8).reshape(3,-1).astype(np.int64);data=raw[0]+(raw[1]<<8)+(raw[2]<<16);data-=(data>>23)<<24;totals=Counter();i=pos=loss=0;maps=[(a//L)*44+a%L for a in ref.transforms(L)];aliases=0
 for g in ref.basis(w,params):
  coeff=np.zeros((len(g),len(g)),dtype=np.int64)
  for m,sign in ref.sectors(g,w):
   n,rank=m.shape[1],ranks[i];z=data[pos:pos+n*rank].reshape(rank,n).copy()
   for row,scale in zip(z,scales[i],strict=True):assert 0<=scale<=1<<36;row[:]=(row*scale+(1<<19))>>20
   pos+=n*rank;i+=1
   if not rank:continue
   ref.small(z,1<<31);assert rank<=512;assert all(sum(int(v)**2 for v in col)<1<<62 for col in z.T);gram=z.T@z;gram=(gram+(1<<21))>>22;ref.small(gram,1<<43)
   for target,s in zip(m,sign):coeff[np.ix_(m[0],target)]+=gram*s
   loss+=n*n*len(m)*36
  aliases+=collect(totals,maps,g,coeff,L);print('L',L,'classes',len(totals),'aliases',aliases,flush=True)
 assert pos==len(data);skip=stationarity(totals,triples,multipliers,L,maps)
 fold=Counter()
 for k,v in totals.items():
  if v:fold[canonical(int(k),L)]+=int(v)
 A=fold.pop((),0);B=fold.pop(canonical(1,L));S=sum(map(abs,fold.values()));assert B>0
 lo=F(-3*(A+S+loss),2*B);print('L',L,'A',A,'B',B,'S',S,'rounding',loss,'skipped',skip,'aliases',aliases,'LOWER',lo,float(lo),flush=True)
 a=F(65227935,10**8);E=-F(3,8)+(F(7,10)-a)*lo;print('CONDITIONAL SS',E,float(E),flush=True)
 return lo
if __name__=='__main__':
 for L in map(int,sys.argv[1:]):audit(L)
