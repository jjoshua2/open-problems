"""Independent exact molecular transfer and best-bound comparison replay.
Uses integer binary search for inverse radii, not generator isqrt.
Run verify_shell.py first (or verify every unique used atomic witness here)."""
from fractions import Fraction as Q
from pathlib import Path
import json,hashlib,csv,sys
from verify_shell import verify,require,COMMIT
ROOT=Path(__file__).resolve().parent
Zs='H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn'.split()
S=10**12
def blob(raw):return hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
def invsq(d):
    # largest nonnegative integer k with k²d<=S² by exact doubling+bisection.
    lo=0;hi=1
    while hi*hi*d<=S*S:lo,hi=hi,hi*2
    while hi-lo>1:
       k=(lo+hi)//2
       if k*k*d<=S*S:lo=k
       else:hi=k
    require(lo*lo*d<=S*S<(lo+1)**2*d,'inverse radius')
    return lo
def checker(rows,prior,manifest,verify_atom=True):
    certs={};nuclear=0
    for r in rows:
       if 'atomic_certificate' not in r:continue
       id=r['id'];raw=(ROOT/'official'/(id+'.json')).read_bytes()
       require(blob(raw)==r['source_sha']==manifest[id],'official source SHA')
       require(r['source_commit']==COMMIT,'source commit')
       x=json.loads(raw,parse_float=Q);p=x['params'];A=[Zs.index(a['el'])+1 for a in p['geometry']]
       coords=[list(map(Q,a['r'])) for a in p['geometry']]
       # Validate full source, no pseudopotential/basis-frozen variant.
       nu,nd=p['N_up'],p['N_dn'];N=nu+nd;Z=sum(A)
       require(x['model']=='Molecule' and x['lattice']=='molecule' and x['boundary']=='O' and N==x['n_electrons'] and p['charge']==Z-N and p['basis']==r['basis'] and not any(p.get(k) for k in ('pseudopotential','frozen_core','variant')),'QMBL geometry metadata')
       require((Z,N,nu-nd)==(r['Z'],r['N'],r['spin']),'sector mismatch')
       # Recompute all pair values using independent loop orientation.
       E=Q(0);pairs=[]
       for j in range(len(A)):
          for i in range(j+1,len(A)):
             d=sum((coords[i][k]-coords[j][k])**2 for k in range(3))
             require(d>0,'coincident atoms');k=invsq(d)
             E+=Q(A[i]*A[j]*k,S);pairs.append([j,i,str(d),k]);nuclear+=1
       require(sorted(pairs)==sorted(r['nuclear_pair_certificates']) and E==Q(r['nuclear_lower_exact']),'nuclear pair or sum mismatch')
       name=r['atomic_certificate'];path=ROOT/name
       require(path.resolve().is_relative_to(ROOT/'certs'),'atom certificate path')
       if name not in certs:
          c=json.load(open(path))
          if verify_atom:verify(c)
          certs[name]=c
       c=certs[name];require((c['Z'],c['N'],c['spin'])==(Z,N,nu-nd),'atomic sector mismatch')
       L=Q(c['lower_total']);require(L==Q(r['atomic_lower_total']),'atomic lower mismatch')
       total=L+E
       require(total==Q(r['lower_total'])==N*Q(r['lower_per_electron']),'exact total/per-particle mismatch')
       old=prior[id];p0=Q(old['storage_total_lower_exact'])
       require(old['registry_blob_sha']==r['old_registry_blob'] and p0==Q(r['old_total']),'comparison registry mismatch')
       require(total-p0==Q(r['gain_total'])==N*Q(r['gain_per_electron']),'comparison gain mismatch')
    return dict(nuclear_pairs=nuclear,atomic_sectors=len(certs))
if __name__=='__main__':
    prior={r['instance']:r for r in csv.DictReader(open(ROOT/'comparison_registry.csv'))}
    manifest={r['id']:r['sha'] for r in json.load(open(ROOT/'molecular_sources.json'))}
    win=json.load(open(ROOT/'molecular_results.json'));lose=json.load(open(ROOT/'molecular_excluded.json'))
    require(len({x['id'] for x in win+lose})==len(win)+len(lose),'duplicates')
    ims=json.load(open(ROOT/'interacting_ims_frontier.json'))
    for rr in win+lose:
       if 'gain_total' not in rr: continue
       c=Q(rr['old_total'])
       if rr['id'] in ims:
           ii=ims[rr['id']];require(ii['source_sha']==rr['source_sha'] and ii['lower_total']==rr['competing_interacting_ims'],'IMS comparison source')
           c=max(c,Q(ii['lower_total']))
       diff=Q(rr['lower_total'])-c
       require(c==Q(rr['best_comparator_total']) and diff==Q(rr['gain_vs_best_total'])==rr['N']*Q(rr['gain_vs_best_per_electron']),'best comparator')
    require(all(Q(x['gain_vs_best_total'])>0 for x in win),'bad gain')
    require(all(Q(x['gain_vs_best_total'])<=0 for x in lose if 'gain_total' in x),'bad exclusion')
    r=checker(win+lose,prior,manifest,verify_atom='--skip-atomic' not in sys.argv)
    print('PASS',len(win),'improved /',len(win)+len(lose),'tested',r,flush=True)
