import sys,base64,hashlib,tarfile,io,json
from fractions import Fraction as F
b=base64.b64decode(sys.stdin.read());assert hashlib.sha256(b).hexdigest()=='17b8ebbf2fc029c2679bbdb59afbdb3204e688c493c5866374a6d8f1d33eab55'
t=tarfile.open(fileobj=io.BytesIO(b));s=t.extractfile('qmbl_qdot2_lower/selected.json').read();assert hashlib.sha256(s).hexdigest()=='60d8427433007d4fe795e3027555c557cb56dd0e1506b859ec2331cf47aa2c7d'
S={x['id']:x for x in json.loads(s)};A=json.load(open(sys.argv[1]))
for c in A['rows']:
 q=S[c['id']]
 for k in ['source','frequency_exact','omega','a','delta','degree','coefficients']:assert c[k]==q[k]
 assert F(c['L'])<=F(q['lower_total']) and F(c['U'])>=F(q['upper_trial_total_at_low_frequency']) and F(c['E1'])<=F(q['relative_E1'][0])
 for x,y in [(F(c['L']),F(q['lower_total'])),(F(c['U']),F(q['upper_trial_total_at_low_frequency'])),(F(c['E1']),F(q['relative_E1'][0]))]:assert abs(x-y)<F(1,10**45)
 print(c['id'],'prior hash, coefficients and three rounded energy anchors PASS')
