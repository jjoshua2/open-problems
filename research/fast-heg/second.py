"""second.py: combine a first and a second-sampler run (needed where the energy is below an extrapolated value)."""
import sys,os,json;sys.path.insert(0,'/home/claude/vf');os.environ['JAX_PLATFORMS']='cpu'
import op_verify
F={}
for l in open('/home/claude/q04/seeds.txt'): p,s=l.split()[:2];F.setdefault(p,s)
out={}
for l in open('/home/claude/q04/second.txt'):
    p,s=l.split()[:2];f=[f'/home/claude/q04/out/{p}/k_{x}.json' for x in (F[p],s)]
    if not all(map(os.path.exists,f)): continue
    c=[json.load(open(x)) for x in f];inst=json.load(open(f"/home/claude/qmbl/data/{c[0]['instance_id']}.json"));e=op_verify.combine(inst,*c);json.dump(e,open(f'/home/claude/q04/out/{p}/entry_second.json','w'),indent=1,default=float)
    out[p]=dict(E=c[1]['energy_per_site']*1e6,s=c[1]['sigma_per_site']*1e6,status=c[1]['status'],qualified=c[1]['qualified'],agree=e['agreement_sigmas'],claim_ready=e['claim_ready'],problems=e['problems'],fail=[g['name'] for g in c[1]['gates']+c[1]['physics_gates'] if g.get('status')=='fail' or g.get('pass') is False])
json.dump(out,open('/home/claude/q04/second.json','w'),indent=1,default=float);print(out)
