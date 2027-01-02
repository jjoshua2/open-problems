#!/usr/bin/env python3
"""Read-only exact source/registry validation for five already-proved continuum restrictions."""
import argparse,csv,json,hashlib,re,copy
from pathlib import Path
from fractions import Fraction as F
H={ "HLi-R3.015_q0_s0_none":"bb6aa18f8d057249c35cd2ca1334be6996c28f61","HLi-R3.015_q0_s0_augccpcv5z":"8629eddef648b678fdee36083bd4a6e023163e57","HLi-R3.015_q0_s0_augccpcvqz":"7078183147263a28add032981ce6fe24cf5aeca1","CH4-g622e3f_q0_s0_none":"81f29e4ff8c1cc22bc828c03840cac762b539475","CH4-g622e3f_q0_s0_augccpcv5z":"4ac6597bec09773262f097efd01ffc46962a19ba","CH4-g622e3f_q0_s0_augccpcvqz":"13942347f8fe30b3003d8dca97f51d885aaef479","Li2-R5.051_q0_s0_none":"54d86f9ac51ed6074babd044d1acd7236bd52fe7","Li2-R5.051_q0_s0_augccpcv5z":"d9e289a31a531cff905354fdd7146cac0cfdc4a1","Li2-R5.051_q0_s0_augccpcvqz":"767aad689be4b9aaca579e5b545bbe21d2d0339d"}
FAMILIES=[("HLi-R3.015_q0_s0",["augccpcv5z","augccpcvqz"],"MOLECULE-SQUARED-RADIUS-HETERO45"),("CH4-g622e3f_q0_s0",["augccpcv5z","augccpcvqz"],"MOLECULE-CONVEX-PAIR3"),("Li2-R5.051_q0_s0",["augccpcv5z"],"MOLECULE-SQUARED-RADIUS-HOMO72")]
KEYS={"model","lattice","n_sites","boundary","n_electrons","params","instance_id","rows"}
PARAMS={"formula","name","charge","N_up","N_dn","basis","geometry","geometry_source"}
Z={"H":1,"Li":3,"C":6}
def git(b):return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
def die(ok,msg):
 if not ok:raise ValueError(msg)
def compatible(d,t):
 for x in (d,t):
  die(set(x)==KEYS and set(x['params'])==PARAMS,'schema/ECP/CPP')
  die(x['model']=='Molecule' and x['lattice']=='molecule' and x['boundary']=='O','model')
  a=x['params'];n=x['n_electrons']; die(a['charge']==0 and n==a['N_up']+a['N_dn']==sum(Z[g['el']] for g in a['geometry']) and x['n_sites']==len(a['geometry']),'literal all-electron sector')
  die(all(set(g)=={'el','r'} and len(g['r'])==3 for g in a['geometry']),'geometry schema')
 die(d['params']['basis']=='none' and t['params']['basis']in {'aug-cc-pCV5Z','aug-cc-pCVQZ'},'basis')
 die(all(d[k]==t[k] for k in KEYS-{'params','instance_id','rows'}),'same top model')
 die(all(d['params'][k]==t['params'][k] for k in PARAMS-{'basis'}),'exact same geometry and spin')
def strict(d,t):
 die(d>t,'nonwinning lower')
def main():
 a=argparse.ArgumentParser();a.add_argument('--sources',type=Path,required=True);a.add_argument('--lower',type=Path,required=True);a.add_argument('--upper',type=Path,required=True);a.add_argument('--out',type=Path,required=True);o=a.parse_args()
 d={};src={}
 for k,sha in H.items():
  b=(o.sources/(k+'.json')).read_bytes();die(git(b)==sha,'source pin');d[k]=json.loads(b,parse_float=str);src[k]={'git':sha,'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b)}
 lo=o.lower.read_bytes();up=o.upper.read_bytes();die(git(lo)=='2ebd82f75e14dd9e11dc54b911668bcadc3f9643' and git(up)=='0df541545f746852a89d96e29138b53f17c2ee2c','ledger pin')
 l={x['instance']:x for x in csv.DictReader(lo.decode().splitlines())};u={}
 for ln in up.decode().splitlines():
  if any(ln.startswith('| Molecule/'+k+' |')for k in H):
   fields=[x.strip()for x in ln.split('|')[1:-1]]
   try:p,r=F(fields[1]),F(fields[2])
   except ValueError:continue
   u.setdefault(fields[0],[]).append((p,r))
 rows=[]
 for family,targets,key in FAMILIES:
  donor=family+'_none';D=l['Molecule/'+donor];die(D['proof_key']==key,'donor proof')
  for suffix in targets:
   tar=family+'_'+suffix;compatible(d[donor],d[tar]);n=d[tar]['n_electrons'];T=l['Molecule/'+tar]
   dp,dt,tp,tt=map(F,(D['physical_lower_exact'],D['storage_total_lower_exact'],T['physical_lower_exact'],T['storage_total_lower_exact']))
   die(F(D['storage_per_physical_factor'])==F(T['storage_per_physical_factor'])==n and dp*n==dt and tp*n==tt,'lower units')
   strict(dp,tp);ups=u['Molecule/'+tar];die(len(ups)==1 and ups[0][0]*n==ups[0][1] and dp<=ups[0][0],'literal current upper/factor')
   rows.append(dict(instance='Molecule/'+tar,donor='Molecule/'+donor,donor_proof=key,N=n,old_physical=str(tp),old_total=str(tt),new_physical=str(dp),new_total=str(dt),gain_physical=str(dp-tp),gain_total=str(dt-tt),upper_physical=str(ups[0][0]),upper_total=str(ups[0][1]),target_source=src[tar],donor_source=src[donor]))
 die(len(rows)==5,'amount')
 controls=[]
 base=d['HLi-R3.015_q0_s0_none'];target=d['HLi-R3.015_q0_s0_augccpcvqz']
 for label,fn in [('different_geometry',lambda a:a['params']['geometry'][1]['r'].__setitem__(2,'3.016')),('spin_mismatch',lambda a:(a['params'].__setitem__('N_up',3),a['params'].__setitem__('N_dn',1))),('ecp_marker',lambda a:a['params'].__setitem__('ecp','ccECP'))]:
  m=copy.deepcopy(target);fn(m)
  try:compatible(base,m)
  except ValueError:controls.append([label,'REJECT'])
  else:raise AssertionError(label)
 nd=l['Molecule/Li2-R5.051_q0_s0_none'];nt=l['Molecule/Li2-R5.051_q0_s0_augccpcvqz']
 compatible(d['Li2-R5.051_q0_s0_none'],d['Li2-R5.051_q0_s0_augccpcvqz'])
 try:strict(F(nd['physical_lower_exact']),F(nt['physical_lower_exact']))
 except ValueError:controls.append(['Li2_QZ_nonwinning_lower','REJECT'])
 else:raise AssertionError('nonwin')
 z={'status':'PASS','scope':'five previously certified continuum lower transfers only','sources':src,'lower_git':git(lo),'upper_git':git(up),'controls':controls,'rows':rows}
 o.out.write_text(json.dumps(z,sort_keys=True,separators=(',',':'))+'\n')
 print('PASS 9 source pins; 5 strict lower gains; 4 controls; exact active upper sanity and factors')
if __name__=='__main__':main()
