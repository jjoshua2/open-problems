from pathlib import Path
from fractions import Fraction as F
import json,hashlib
def sha(n):return hashlib.sha256(Path(n).read_bytes()).hexdigest()
prior=json.loads(Path('prior-exact.json').read_text())
L0=36*F(prior['lower']);oldout=36*F(prior['decimal']);out={}
for arm in ('ctrl','transfer'):
 A=Path(arm);rec=json.loads((A/'solve-receipt.json').read_text());assert rec['iterations']==2000 and rec['certificate_stop']==48 and rec['source_seed_sha']==sha('prior-U6.npz')
 h,n=(A/'CANDIDATE.sha256').read_text().split();assert n=='candidate.npz' and h==sha(A/n)==rec['candidate_sha']
 r=json.loads((A/'exact.json').read_text());raw=36*F(r['lower']);floor=36*F(r['decimal']);assert floor<=raw<floor+F(36,10**6)
 out[arm]=dict(candidate_sha=h,raw=str(raw),raw_display=float(raw),outward=str(floor),outward_display=float(floor),strict_raw_gain=raw>L0,raw_gain=str(raw-L0),outward_gain=str(floor-oldout),raw_gain_display=float(raw-L0),exact=r)
tr=F(out['transfer']['raw']);co=F(out['ctrl']['raw']);out['prior_raw']=str(L0);out['prior_outward']=str(oldout)
out['absolute_transfer_pass']=tr>=F('-24.82');out['absolute_target']='-24.82';out['relative_incremental_pass']=tr-co>=F('.018');out['relative_raw_gain']=str(tr-co);out['relative_raw_gain_display']=float(tr-co);out['relative_threshold']='.018'
Path('gate-receipt.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)
