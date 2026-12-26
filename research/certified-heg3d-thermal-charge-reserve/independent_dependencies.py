from fractions import Fraction as F
import gzip,base64,json,hashlib,sys
A=json.load(open(sys.argv[1]))
cluster=json.loads(gzip.decompress(base64.b64decode(open(sys.argv[2]).read())))
b=open(sys.argv[3]).read().split();payload=base64.b64decode(b[1])
assert hashlib.sha256(payload).hexdigest()==b[0]
D=json.loads(gzip.decompress(payload))
for a in A:
 N=int(a['id'].split('_')[1]);r=F(a['prior']['rs'])
 t=[z for z in cluster['trials']if z['N']==N and F(z['rs'])==r and z['Nc']==3];assert len(t)==1 and F(t[0]['U'])/r==F(a['U'])
 assert next(z for z in D['rows']if z['id']==a['id'])==a['prior']
print('all four exact Nc3 U/ref and entire prior dual row identical')
# confirm frozen verifier exact constants for positive component bounds
source=open(sys.argv[4]).read()
from ast import literal_eval
for label,p in [('windows',D['windows']),('reciprocal',D['reciprocal'])]:
 q=literal_eval(next(s.split('=',1)[1]for s in source.splitlines()if s.startswith(label+'=')))
 assert q==p
print('all window and reciprocal directed denominators match exact prior')
