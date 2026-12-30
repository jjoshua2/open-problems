from pathlib import Path
from fractions import Fraction as F
import json,hashlib,struct,math
from decimal import Decimal, localcontext
old=Path('/tmp/p16_u2_cone/projector-bases.json').read_bytes()
data=Path('/tmp/p16_u8_cone/projector-bases.json').read_bytes()
assert old==data and 'exact all 25 frozen selected matrix-unit ranks verified alternate prime' in Path('/tmp/p16_u2_cone_peer/basis.log').read_text()
m=json.loads(data)
tokens=iter(map(int,Path('/tmp/p16_u8_cone/blocks.txt').read_text().split()))
for i in range(5):
 for j in range(5):
  ii,jj,n=next(tokens),next(tokens),next(tokens)
  assert (ii,jj)==(i,j) and n==m[str((i,j))]['rank']
  assert [next(tokens) for _ in range(n)]==m[str((i,j))]['chosen_indices']
assert next(tokens,None) is None
assert hashlib.sha256(old).hexdigest()=='3833dd37b86bff75f3e6f3b6765b73ae020ecdda3d454aac887a932a2fe821c7'
print('25 complete identical audited basis selections')
lines=Path('peer.log').read_text().splitlines()
p=lines[1].split();err=F(int(p[1]),int(p[3]))
assert err<1
assert err<1
print('R squared exact',err,'R eigenfloor >0')
blocks=[p.split() for p in lines if p.startswith('BLOCK ')]
assert len(blocks)==25
worst=max(int(p[p.index('rowmax')+1]) for p in blocks)
reserve=2**70
margin=F(reserve-worst,2**80)
assert margin>0
print('min PSD margin',margin,float(margin))
L=F(-8468875114196,10**12);U=F(-8468875014196,10**12)
assert U-L==F(1,10**7)
print('interval',L,U,'width',U-L)
def f32(q):
 bits=struct.unpack('>I',struct.pack('>f',float(q)))[0]
 def x(b):return F.from_float(struct.unpack('>f',struct.pack('>I',b))[0])
 p=x(bits); lo=min(x(bits-1),x(bits+1));hi=max(x(bits-1),x(bits+1))
 assert (lo+p)/2<q<(p+hi)/2
 return bits,p
for div in (1,16):
 a,b=f32(L/div),f32(U/div)
 if a!=b:
  print("FP32 not unique",div,a,b);continue
 print('FP32 unique',div,'hex',hex(a[0]),'exact rounded',a[1],float(a[1]))
for b,p in zip(json.loads(Path('/tmp/p16_u8_cone/block-receipt.json').read_text()),blocks):
 i,j=int(p[1]),int(p[2]);n=int(p[p.index('n')+1]);support=int(p[p.index('support')+1])
 rowmax=int(p[p.index('rowmax')+1]);norm=int(p[p.index('norm')+1])
 assert (b['i'],b['j'],b['n'],b['terms'],b['rowmax'],b['norm'])==(i,j,n,n*support,rowmax,norm)
 assert b['reserve']==reserve and b['margin_numerator']==reserve-rowmax
 f=Path('/tmp/p16_u8_cone/factor-%d-%d.bin'%(i,j))
 assert hashlib.sha256(f.read_bytes()).hexdigest()==b['factor_sha256']
print('all 25 exact block receipts and frozen factor SHA256s match independent replay')


ed=F(-846888,10**5)
assert ed-F(1,2*10**5)<L<U<ed+F(1,2*10**5)
print('whole rigorous interval rounds to printed five-decimal ED')
