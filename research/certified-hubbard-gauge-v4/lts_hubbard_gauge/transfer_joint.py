"""Transfer proven gauge certificate to audited rectangular P/PA QMBL U=8 rows."""
import json,csv
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from cert_gauge import coverage,coefficients,gauges,geometry,pos
from cert_gauge_joint import coverage as joint_coverage,coefficients as joint_coefficients
HERE=Path(__file__).parent
PREV=HERE.parent/'qmbl_density_transfer';NEW=HERE.parent/'qmbl_hubbard_3x3'

def signed_coverage(L,M,bd):
 coverage(L,M)
 joint_coverage(L,M)
 gc=Counter();gh=Counter()
 for x,y in product(range(L),range(M)):
  ss=[((x+i)%L,(y+j)%M) for i,j in pos];g=[(-1)**((y+j)//M) if bd=='PA' else 1 for i,j in pos]
  for i,j,t,z in gauges():
   key=(t,*sorted((ss[i],ss[j])));gc[key]+=z;gh[key]+=z*g[i]*g[j]
  # Physical nearest-neighbor hopping sign is seam-sensitive; local phase removes it.
  for i,j,t in geometry()[0]:
   a,b=ss[i],ss[j];s=-1 if bd=='PA' and a[0]==b[0] and {a[1],b[1]}=={0,M-1} else 1
   assert s==g[i]*g[j]
 assert gc and gh and all(v==0 for v in gc.values())
 # nearest hopping gauge absent; only t=1,2 require signed zero-sum
 assert all(v==0 for key,v in gh.items() if key[0]>0)

def main():
 candidates={}
 for label,fn in [('fixed_gauge',coefficients),('joint_gauge',joint_coefficients)]:
  p,c,q=fn();candidates[label]=(F(c,q),F(int(4*p[5]+4*p[6]+p[7]),q))
 base={r['instance']:r for r in csv.DictReader((PREV/'bounds.csv').open())};prev={r['instance']:r for r in csv.DictReader((NEW/'improvements.csv').open())};rows=[];improved=[]
 for r in json.loads((PREV/'inputs.json').read_text()):
  if not r['id'].startswith('Hubbard/'):continue
  n=r['n'];nf=r['params']['Nf'];dens=F(2*nf,n)
  if r['periods'] is None:continue
  (L,a),(b,M)=r['periods'];assert a==b==0 and L*M==n and r['params']['U']==8
  try:signed_coverage(L,M,r['boundary'])
  except AssertionError:
   print('excluded coverage',r['id'],flush=True);continue
  lines={k:(C+dens*mu)/6 for k,(C,mu) in candidates.items()};winner=max(lines,key=lines.get);lo=lines[winner];old=F(prev.get(r['id'],base[r['id']])['lower_site']);free=F(base[r['id']]['elementary_lower']);best=max(old,free)
  listed=r['listed_variational'] or r['listed_best'];assert lo<=F(str(listed['e']))/n
  row=dict(instance=r['id'],sites=n,n_up=nf,n_down=nf,density=str(dens),boundary=r['boundary'],periods=json.dumps(r['periods']),winner=winner,all_new_lines=json.dumps({k:str(v) for k,v in lines.items()}),lower_site=str(lo),lower_total=str(lo*n),lower_site_decimal=float(lo),prior_best=str(best),delta_site=str(lo-best),delta_decimal=float(lo-best),improved=lo>best,source=r['source'],source_blob_sha=r['source_blob_sha'])
  rows.append(row)
  if lo>best:improved.append(row)
 for name,table in [('transfer_joint_all.csv',rows),('transfer_joint_improved.csv',improved)]:
  with (HERE/name).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(table)
 print('validated rows',len(rows),'improved',len(improved))
 for r in improved:print(r['instance'],r['lower_site'],r['delta_decimal'])
if __name__=='__main__':main()
