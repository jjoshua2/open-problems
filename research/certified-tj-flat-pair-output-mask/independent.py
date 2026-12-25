from fractions import Fraction as Q
from itertools import combinations
import json, gzip, base64, hashlib
from collections import defaultdict,Counter
def graph(n):
 if n==16:return [(i,j) for i in range(n) for j in range(i+1,n) if abs(i//4-j//4)+abs(i%4-j%4)==1]
 return [(i,j) for i in range(n) for j in range(i+1,n) if (j-i)%26 in (1,25,5,21)]
def models(n,h):
 E=graph(n);M=len(E);V=set(range(n));dct=defaultdict(dict);hist=Counter()
 for hh in combinations(range(n),h):
  H=set(hh);B=V-H;hole=[e for e in E if set(e)<=H];occ=[e for e in E if set(e)<=B];a=len(hole);hist[a]+=1
  near={i:sum(i in e and bool(set(e)&H) and not set(e)<=H for e in E) for i in B}
  dout={i:sum(i in e for e in occ) for i in B}
  # Ordered endpoint-star coefficient from each occupied e; explicit hole-centered overlaps
  f=sum((1+2*near[i])*(dout[i]+1) for i in B if dout[i])
  of=sum(2*near[i]*(dout[i]+1) for i in B if dout[i])
  for i in H:
   b=sum(i in e for e in hole);d=sum(i in e and not set(e)<=H for e in E)
   f+=2*b*d;of+=2*b*d
  rr=sum(sum(set(e).isdisjoint(H-set(t)) for e in E) for t in hole)
  if h==2:assert rr==M*a
  else:assert rr==44*a+sum(tuple(sorted(H-set(t))) in E for t in hole)
  for k in (1,2,4):
   an=Q(k,4*M)*sum((a+1+2*near[i])*(dout[i]+1) for i in B if dout[i])
   ao=Q(k,4*M)*sum((a+2*near[i])*(dout[i]+1) for i in B if dout[i])
   old=Q(a)+Q(k,M)*(Q(f,4)-a);off=Q(a)+Q(k,M)*(Q(of,4)-a)
   cre=(Q(rr,M) if k==1 else Q(a))+Q(k,M)*(Q(f,4)-a)
   co=(Q(rr,M) if k==1 else Q(a))+Q(k,M)*(Q(of,4)-a)
   for name,z in zip(('old','off','create','create_off','ann','ann_off'),(old,off,cre,co,an,ao)):
    d=dct[str(k),name];d[a]=max(d.get(a,z),z)
 print('geometry',n,h,M,sum(hist.values()),dict(sorted(hist.items())))
 return dct
def primal(v,A,C):
 # vertex support <=3; with n active nonzero weights, n-1 of two moment bounds tight
 cand=[]
 aa=list(v)
 for i in aa:
  if i<=A and int(i>=3)<=C:cand.append(v[i])
 for i,j in combinations(aa,2):
  for ci,cj,b in [(i,j,A),(int(i>=3),int(j>=3),C)]:
   if ci==cj:continue
   t=(b-cj)/(ci-cj)
   if 0<=t<=1 and t*i+(1-t)*j<=A and t*int(i>=3)+(1-t)*int(j>=3)<=C:cand.append(t*v[i]+(1-t)*v[j])
 for i,j,l in combinations(aa,3):
  a,b,c=i-l,j-l,A-l
  d,e,f=int(i>=3)-int(l>=3),int(j>=3)-int(l>=3),C-int(l>=3)
  den=a*e-b*d
  if den:
   x=(c*e-b*f)/den;y=(a*f-c*d)/den;z=1-x-y
   if min(x,y,z)>=0:cand.append(x*v[i]+y*v[j]+z*v[l])
 return max(cand)
def main(inp,encoded):
 z=base64.b64decode(encoded);assert hashlib.sha256(z).hexdigest()=='1a6f0dc002a31d0d4f6b95a3d7e84a3360997a2319b8d50b7329c7e44142d221'
 out=json.loads(gzip.decompress(z));mm={(m['N'],m['h']):models(m['N'],m['h']) for m in out['models']}
 for m in out['models']:
  d=mm[m['N'],m['h']]
  for k,v in m['values'].items():
   for name,row in v.items():assert d[k,name]=={int(i):Q(j) for i,j in row.items()}
 cnt=Counter()
 for r,s in zip(inp,out['rows']):
  assert r['instance']==s['instance'] and r.get('T','0')==s['T']
  n=int(r['instance'].split('_')[1]);h=int(r['instance'].split('_')[3][1:]);m=mm[n,h]
  A,C=Q(r['A']),Q(r['C']);t=s['T']!='0'
  for x,y in zip(r['rows'],s['rows']):
   k=x['k'];D={name:primal(m[str(k),name],A,C) for name in y['candidates']}
   assert D=={name:Q(v) for name,v in y['candidates'].items()}
   assert D['old']==Q(x['prior']) and D['off']==Q(x['prioroff'])
   g=min(D[v] for v in ('old','ann','create'));f=min(D[v] for v in ('off','ann_off','create_off'))
   ag=min(max(m[str(k),v].values()) for v in ('old','ann','create'));af=min(max(m[str(k),v].values()) for v in ('off','ann_off','create_off'))
   assert (g,f,ag,af)==tuple(Q(y[v]) for v in ('upper','offdiag_upper','all_state_new','all_state_off_new'))
   assert Q(y['gain'])==D['old']-g and Q(y['offgain'])==D['off']-f
   assert Q(y['state_gain'])==ag-g and Q(y['state_offgain'])==af-f
   cnt[k,t,'total']+=1;cnt[k,t,'gain']+=g<D['old'];cnt[k,t,'offgain']+=f<D['off'];cnt[k,t,'state']+=g<ag
 print('all 2772 candidate endpoints / 462 total/off rows independently exact primal PASS')
 print(sorted(cnt.items()))

# Usage: inputs.json contains original checker G+T; results.log is manifest result blob.
if __name__=='__main__':
 import sys
 main(json.load(open(sys.argv[1])),open(sys.argv[2]).read().strip().split()[-1])
