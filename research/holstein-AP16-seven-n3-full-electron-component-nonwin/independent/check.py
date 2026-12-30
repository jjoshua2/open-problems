from pathlib import Path
import json,hashlib
p=Path('/tmp/ap16_seven_component')
a=json.load(open(p/'component-preflight.json'));z=Path('audit.log').read_text().splitlines()
assert list(map(int,z[0].split()[2:]))==[a[k] for k in ['P','Qc','EPP','EPQ']]
s=z[1].split();assert [int(s[j])for j in [1,3,7]]==[a[k]for k in ['components','internalEdges','packedSlots']]
assert int(s[5])==16 and s[9]==a['componentSHA']
assert list(map(int,z[2].split()[1:]))==a['histogram']
assert sum(a['histogram'])==a['components'] and sum((i+1)*n for i,n in enumerate(a['histogram']))==a['Qc']
assert sum((i+1)*(i+2)//2*n for i,n in enumerate(a['histogram']))==a['packedSlots']
# Exact input slice and prior proof manifests; no solver run.
assert hashlib.sha256(Path('/tmp/ap16_weighted_seven_pair_peer/SHA256SUMS').read_bytes()).hexdigest()=='90ff885d6ac57f34fd38f974967b674696e9b0cb23b9ccbe17d4173c6bbfebbe'
assert hashlib.sha256(Path('/tmp/ap16_weighted_seven_pair/SHA256SUMS').read_bytes()).hexdigest()=='a9423ef5a184f36874507d1d898d3a47215dbd9743ccff220b5d6705c0bf1cda'
assert Path('input.txt').read_bytes()==(p/'n3-input.txt').read_bytes()
cert=json.load(open(p/'certificate.json'));assert cert=={'n':3,'status':'fixed-CG-nonwin','componentSHA':a['componentSHA']}
assert not (p/'witness-n3.txt').exists()
log=(p/'proof.log').read_text();assert 'packed Cholesky complete' in log and 'CG nonpositive direction step 19 den -5.9417e+08' in log
assert 'sole witness frozen' not in log and 'exact inverse-action upper complete' not in log
wrapper=(p/'launch-original-wrapper.py').read_text()
assert wrapper.index('assert r.ru_maxrss<=3.5*1024*1024')<wrapper.index("open('resources.json','w').write_text")
assert (p/'resources.json').stat().st_size==0
rr=json.load(open(p/'resources-recovered.json'));assert rr['maxRssKiB'] is None and rr['noRerun']
print('Exact graph/census/hash and prior input controls PASS. Fixed CG nonwin is numeric-only; no q or negative vector saved; exact target not disproved.')
print('Original wrapper resource-file write invalid after assertion; recorded author max RSS unknown; no rerun.')
