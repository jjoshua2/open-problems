"""Combine the finished pairs with the verifier's combine() and print the table."""
import json,glob,os,sys;sys.path.insert(0,'/home/claude/vf');os.environ['JAX_PLATFORMS']='cpu'
import op_verify
R={r['pr']:r for r in json.load(open('rows.json')) if r['instance'][:3]=='HEG'};S={}
for l in open('seeds.txt'): p,s=l.split()[:2];S.setdefault(int(p),[]).append(s)
X={}
for l in open('extra.txt'): p_,s_=l.split()[:2];X.setdefault(int(p_),[]).append(s_)
out=[]
for p,ss in S.items():
    f=[f'out/{p}/k_{s}.json' for s in ss]
    if not all(map(os.path.exists,f)): continue
    if json.load(open(f'code/{p}/info.json'))['sha']!=R[p]['checkpoint_sha256']: continue      # the entry has a newer version
    c=[json.load(open(x)) for x in f];inst=json.load(open(f"/home/claude/qmbl/data/{c[0]['instance_id']}.json"));e=op_verify.combine(inst,*c);json.dump(e,open(f'out/{p}/entry.json','w'),indent=1,default=float)
    r=R[p];E0,s0=float(r['energy_per_site']),float(r['sigma_per_site']);t=e['target'];E,s=e['energy_per_site'],e['sigma_per_site']
    rh=[float(g['detail'].split('=')[-1]) for q in c for g in q['gates'] if g['name']=='rhat'];w=sorted({g['name'] for q in c for g in q['gates'] if g['status']=='warn'});bad=[g['name'] for q in c for g in q['gates'] if g['status']=='fail']+[g['name'] for q in c for g in q['physics_gates'] if not g['pass']]
    out.append(dict(pr=p,inst=c[0]['instance_id'],claimed=E0*1e6,sc=s0*1e6,E=E*1e6,s=s*1e6,z=(E-E0)/(s*s+s0*s0)**.5,agree=e['agreement_sigmas'],verified=e['verified'],claim_ready=e['claim_ready'],problems=e['problems'],bar=t and t['energy_per_site']*1e6,sb=t and (t['sigma_per_site'] or 0)*1e6,record=e['new_record'],rhat=max(rh),warn=w,bad=bad,e=[q['energy_per_site']*1e6 for q in c],extra=[(json.load(open(f'out/{p}/k_{x}.json')) if os.path.exists(f'out/{p}/k_{x}.json') else None) for x in X.get(p,[])],kc=[q.get('kernel_check') for q in c]))
for r in out:
    n=len(r['extra']);x=[q for q in r['extra'] if q];r['npend']=n-len(x);r['ex']=[(q['energy_per_site']*1e6,q['sigma_per_site']*1e6,bool(q['qualified'])) for q in x];del r['extra']
json.dump(out,open('report.json','w'),indent=1,default=float)
for r in sorted(out,key=lambda r:r['inst']): print(f"#{r['pr']:<4}{r['inst'][6:]:<20} claimed {r['claimed']:.2f}±{r['sc']:.2f}  full {r['E']:.2f}±{r['s']:.2f}  shift {r['z']:+.1f}σ  seeds {r['agree']:.1f}σ  {'PASS' if r['verified'] else 'FAIL'} rhat {r['rhat']:.4f} margin {(r['bar']-r['E'])/(r['s']**2+r['sb']**2)**.5 if r['bar'] else float('nan'):.0f}σ warn {r['warn']} {r['bad']} {r['problems']}")
