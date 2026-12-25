"""Independent reconstruction and spectral checks of all active adaptive-tree table witnesses."""
import json,sys,importlib.util,concurrent.futures
from pathlib import Path
from fractions import Fraction as Q
from replay_atomic_tables import replay as expverify
ROOT=Path(__file__).resolve().parent
def check(c,msg):
 if not c:raise ValueError(msg)
def loadmod(path,name):
 spec=importlib.util.spec_from_file_location(name,path);mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod);return mod
def verify_shell(args):
 z,w=args;path=ROOT/'witnesses'/w['path']
 c=json.load(open(path));check(c['Z']==z,'charge')
 mod=loadmod(ROOT/'witnesses'/('capped/verify_shell.py' if w['type']=='capped' else 'verify_shell.py'),w['type']+'_verification')
 v=mod.verify(c)
 ze=Q(c['Zeff']);out=[];tail=[Q(c['high_lower'])]
 for l,j,x,_,last in c['levels']:
  if last:tail.append(Q(x))
  else:
   out += [ze**2*Q(x)]*(2*l+1)
 check(out==list(map(Q,w['levels'])) and ze**2*min(tail)==Q(w['tail']) and -ze**2*Q(c['reference_scaled'])==Q(w['constant']),'shell exact spectral transfer')
 return v['radial_checks']
def main():
 tables=json.load(open(ROOT/'active_tables.json'));ref={w['key']:w for T in json.load(open(ROOT/'exp_tables.json')).values() for w in T}
 ex=0;det=0;other=[]
 for z,ws in tables.items():
  z=int(z)
  for w in ws:
   if w['type']=='exponential':
    c=ref[w['key']];check(c['Z']==z,'charge');det+=expverify(c);ex+=1
    vals=[Q(x) for l,j,x,_ in c['levels'] for i in range(2*l+1)]
    check(vals==list(map(Q,w['levels'])) and Q(w['tail'])==Q(-z*z,50) and Q(w['constant'])==Q(c['constant']),'exp transfer')
   else:other.append((z,w))
 print('PASS',ex,'exponential radial tables',det,'determinant checks',flush=True)
 with concurrent.futures.ProcessPoolExecutor(max_workers=4) as jobs:
  n=0;checks=0
  for c in jobs.map(verify_shell,other):
   n+=1;checks+=c
   if n%5==0:print('verified shell',n,'/',len(other),flush=True)
 print('PASS',len(other),'screened-shell certificates',checks,'independent interval LDL radial checks')
if __name__=='__main__':main()
