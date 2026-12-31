import tarfile,hashlib,json
from pathlib import Path
from fractions import Fraction as F
P=Path(__file__).resolve().parent; proof=P/'O3-proof.tar.gz'; audit=P/'O3-audit.tar.gz'
def sha(b):return hashlib.sha256(b).hexdigest()
assert sha(proof.read_bytes())=='0969d43ae1fe14530994ba4e6d167ebd76db8052c09e1a0b3f55c5ae70801265'
assert sha(audit.read_bytes())=='d0f5163e6251e0734b0508157e9f1c0b9dd9ade053a38146c9f80bc32a53ded3'
with tarfile.open(proof) as t:
 base='qmbl_o3_w411_upper_package/'; read=lambda n:t.extractfile(base+n).read()
 manifest=read('SHA256SUMS'); count=0
 for l in manifest.decode().splitlines():
  h,f=l.split(maxsplit=1);assert sha(read(f.removeprefix('./')))==h,(f,h);count+=1
 raw=read('official/O3-w411_q0_s0_none.json')
 blob=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
 current=(P.parent/'upper_coverage_scale_design/source/Molecule/O3-w411_q0_s0_none.json').read_bytes();assert raw==current and blob=='e7939958150e65603146e9ad8da6c0b99275db69'
 reg=json.loads(read('registered.json'));assert reg['instance_id']=='Molecule/O3-w411_q0_s0_none' and reg['official_blob']==blob and reg['basis']=='none' and reg['electrons']==24 and F(reg['upper_exact'])==F(-56188609,250000)
 assert all(F(c['energy_upper_exact'])==F(reg['upper_exact']) for c in reg['contractions'])
 o=json.loads(raw);assert o['params']['N_up']==o['params']['N_dn']==12 and o['params']['charge']==0 and o['params']['basis']=='none' and o['boundary']=='O'
 (P/'O3-registered.json').write_bytes(read('registered.json'))
 manifest_sha=sha(manifest)
with tarfile.open(audit) as t:
 base='qmbl_o3_w411_refined_upper_audit/'; read=lambda n:t.extractfile(base+n).read()
 a=read('AUDIT.md');(P/'O3-audit.md').write_bytes(a)
 for f in ['hash.log','manifest.log','independent.log','independent_reflection.log','eri_random.log','cached.log']:
  (P/('O3-audit-'+f)).write_bytes(read(f))
 assert b'3237 determinants' in a and b'-56188609/250000' in a.replace('−'.encode(),b'-')
receipt=dict(proof_sha=sha(proof.read_bytes()),audit_sha=sha(audit.read_bytes()),manifest_sha=manifest_sha,manifest_count=count,source_blob=blob,source_byte_match=True,upper_exact=reg['upper_exact'],method='archived already independently audited continuum trial, no new numerical rerun')
(P/'O3-RETROSPECTIVE.json').write_text(json.dumps(receipt,indent=2)+'\n');print(receipt)
