"""Variational-consistency audit of leaderboard harvest data.
Flags rows where a variational-bound energy sits below the instance's rigorous
(exact/ED) reference by more than 6 combined sigmas. Non-variational methods
(CC, AFQMC, extrapolated/projected rows) are excluded by keyword.
Run: python3 audit.py /path/to/quantum-many-body-leaderboard/data"""
import json, glob, sys
NONVAR = ('ccsd','ccsd(t)','ccsdt','rccsd','mkmrcc','afqmc','cp-afqmc','extrapolat','projected','lanczos')
root = sys.argv[1] if len(sys.argv)>1 else '/tmp/qmbl-data/data'
flags=[]
for path in glob.glob(root+'/**/*.json', recursive=True):
    try: d=json.load(open(path))
    except Exception: continue
    if not isinstance(d, dict): continue
    rows=d.get('rows')
    if not isinstance(rows, list): continue
    iid=d.get('instance_id','?')
    ref=[]; var=[]
    for r in rows:
        if not isinstance(r, dict): continue
        m=(r.get('method') or '').lower() if isinstance(r.get('method'),str) else ''
        bt=(r.get('bound_type') or '').lower() if isinstance(r.get('bound_type'),str) else ''
        det=(str(r.get('method_detail')) or '').lower()
        e=r.get('energy')
        if not isinstance(e,(int,float)): continue
        s=r.get('sigma') if isinstance(r.get('sigma'),(int,float)) else 0
        nonvar = any(k in m or k in bt or k in det for k in NONVAR)
        is_ref = ('exact' in bt or m.strip()=='ed')
        if is_ref: ref.append((e,s))
        elif bt=='variational' and not nonvar: var.append((e,s,m,det))
    if not ref: continue
    e0=min(e for e,_ in ref); s0=[x[1] for x in ref if x[0]==e0][0]
    for ev,sv,mv,dv in var:
        if ev < e0 - 6*(sv+s0) - 1e-9:
            flags.append(dict(instance=iid, energy=ev, method=mv, detail=dv[:60], exact=e0, violation_mha=(e0-ev)*1000, sigma=sv, sigma_exact=s0))
flags=[f for f in flags if f['violation_mha']>0.01]
flags.sort(key=lambda x:-x['violation_mha'])
print(json.dumps(flags, indent=1))
