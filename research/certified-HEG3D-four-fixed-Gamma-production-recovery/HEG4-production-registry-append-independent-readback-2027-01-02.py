from pathlib import Path
import hashlib,json,collections,re,csv
from fractions import Fraction as F
p=Path('/tmp');old=p/'Shastry64-poly-final-registry.md';new=p/'HEG4-production-final-registry.md';x=p/'HEG4-production-crosscomparison.json';lower=p/'HEG3D-four-production-recovery-common-source-20270102/CURRENT-LOWER.csv'
H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert H(old)=='43498ec02b5ad91c02436917c0affc008f8e9ec675d4bf0ba4b98cf970e149c4' and H(new)=='ebff4f8bf5b5af0a7a089e43e1acf8b76b5011cde2bf2ee457c9c7d314d25b51' and H(x)=='db94b439780f3da874a88ce483ff1e147a921e0e8d2844dc4790ee091ecefc20' and H(lower)=='5acffc68cacad2473d279604d0adf77eb469b8caa732a7dcb2414e1d0866ac61'
assert new.read_bytes().startswith(old.read_bytes())
def rows(t):
 d=collections.Counter()
 for l in t.splitlines():
  if l.startswith('|'):
   v=l.split('|')[1].strip().strip(chr(96))
   if re.match(r'^[A-Za-z0-9_-]+/\S+',v):d[v.split()[0]]+=1
 return d
o=rows(old.read_text());n=rows(new.read_text());c=json.loads(x.read_text());assert c['status']=='PASS' and len(o)==1425 and len(n)==1429 and len(c['rows'])==4
assert n==o+collections.Counter({v['id']:1 for v in c['rows']}) and not any(v['id'] in o for v in c['rows'])
app=new.read_bytes()[len(old.read_bytes()):].decode();ls=[l for l in app.splitlines() if l.startswith('| HEG3D/')]
assert len(ls)==4
ld={r['instance']:r for r in csv.DictReader(lower.open())}
for line,v in zip(ls,c['rows']):
 z=[c.strip() for c in line.split('|')[1:-1]]
 assert z[0]==v['id'] and F(z[1])==F(v['physical_upper']) and F(z[2])==F(v['raw_upper'])==v['N']*F(z[1]) and F(z[4])==F(v['physical_lower'])==F(ld[z[0]]['physical_lower_exact']) and F(ld[z[0]]['storage_total_lower_exact'])==F(v['raw_lower'])
 assert 'negative first upper' in z[3] if v['negative'] else 'positive first upper; coverage only' in z[3]
 assert z[5]=='[Proof](research/certified-HEG3D-four-fixed-Gamma-production-recovery/RESULT.md)'
 assert v['negative']==(F(z[1])<0)
print('EXACT PREFIX',len(old.read_bytes()),'new bytes',len(new.read_bytes()),'unique',len(o),len(n),'rows',sum(o.values()),sum(n.values()),'negative',sum(v['negative'] for v in c['rows']))
print('PASS no old rows modified; four first explicit uppers; immutable lower pin')
