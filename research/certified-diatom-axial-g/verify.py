import argparse,json,hashlib,subprocess,sys,os,math
from fractions import Fraction as F
from pathlib import Path
from ival import PI
def blob(p):
 b=Path(p).read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
for r in json.load(open('sources.json')):assert blob(r['local'])==r['sha'],r
def atan(q,n):
 x=F(1,q);a=sum(((-1)**i*x**(2*i+1)/(2*i+1)for i in range(n)),F(0));b=a+(-1)**n*x**(2*n+1)/(2*n+1);return min(a,b),max(a,b)
u,v=atan(5,40);w,z=atan(239,14);assert F(float(PI.l))<=16*u-4*z<16*v-4*w<=F(float(PI.h))
print('PASS all pinned official/BSE hashes and exact pi bracket',flush=True)
parser=argparse.ArgumentParser();parser.add_argument('--case');args=parser.parse_args()
for row in json.load(open('registered.json')):
 n=row['id'].split('/')[-1]
 if args.case and args.case!=n:continue
 env=dict(os.environ);env['OPENBLAS_NUM_THREADS']='1'
 for mode in ['STRICT','ALT']:
  env.pop('STRICT',None);env.pop('ALT',None);env[mode]='1'
  subprocess.run([sys.executable,'replay_multi.py',n],env=env,check=True)
 for script in ['exact_eigs.py','retained.py']:
  env.pop('STRICT',None);env.pop('ALT',None)
  subprocess.run([sys.executable,script,n],env=env,check=True)
 a=json.load(open(n+'-exact.json'));floor=min(F(x['total_exact'])for x in a)
 if 'signs' in row:
  rs=json.load(open(n+'-retained.json'))
  vals=[next(t['total']for t in rs[suf]if t['signs']==row['signs'])for suf in ('_strictmulti','_altmulti')]
  floor=max(floor,F((min(F(float(v)) for v in vals)*1000000).__floor__(),1000000))
 assert floor>=F(row['lower_total']),(n,floor,row['lower_total'])
 assert F(row['lower_total'])==row['N']*F(row['lower_per_electron'])
 print('PASS',n,'registered exact total',row['lower_total'],flush=True)
