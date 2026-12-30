import re,json,hashlib
from fractions import Fraction as F
import numpy as np
r=[]
for l in open('blocks.log'):
 if l.startswith('BLOCK ') and l.split()[1].isdigit():
  m=re.match(r'BLOCK (\d+) (\d+) n (\d+) terms (\d+) minpivot (\S+) rowmax (\d+) reserve (\d+) margin (\S+) norm (\d+) PASS',l)
  assert m,l
  i,j,n,t,p,mx,res,marg,norm=m.groups();r.append({'i':int(i),'j':int(j),'n':int(n),'terms':int(t),'rowmax':int(mx),'reserve':int(res),'margin_numerator':int(res)-int(mx),'norm':int(norm),'factor_sha256':hashlib.sha256(open(f'factor-{i}-{j}.bin','rb').read()).hexdigest()})
assert len(r)==25
k=min(r,key=lambda x:x['margin_numerator']);print(k);print('minimum margin',k['margin_numerator']/2**80,'max row norm',max(x['norm'] for x in r))
json.dump(r,open('block-receipt.json','w'),indent=2)
L=F(-10552218091567,10**12);U=F(-10552217991567,10**12)
results=[]
for div in [1,16]:
 a,b=L/div,U/div
 f=np.float32(float((a+b)/2));fp=np.nextafter(f,np.float32(-np.inf));fn=np.nextafter(f,np.float32(np.inf))
 midlo=(F(float(f))+F(float(fp)))/2;midhi=(F(float(f))+F(float(fn)))/2
 print(div,'FP32 bits',hex(f.view('uint32').item()),'strict bin',midlo<a and b<midhi,'margins',float(a-midlo),float(midhi-b))
 results.append(dict(div=div,L=str(a),U=str(b),value=str(F(float(f))),bits=hex(f.view('uint32').item()),midlo=str(midlo),midhi=str(midhi),pass_strict=midlo<a and b<midhi))
json.dump(results,open('fp32-receipt.json','w'),indent=2)
