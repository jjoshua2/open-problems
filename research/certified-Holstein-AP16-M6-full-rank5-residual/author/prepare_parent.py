import json,os,pathlib
from fractions import Fraction as F
s=pathlib.Path(os.environ.get('AP16_SPARSE_DIR','/tmp/ap16_m6_selected'));c=pathlib.Path(os.environ.get('AP16_CONTROL_DIR','/tmp/ap16_m5_residual'))
r=json.load(open(s/'correction.json'));p=json.load(open(s/'parent-exact.json'));q=json.load(open(s/'score.json'))
N0,M0,S0=map(int,[p['N8'],p['M8'],p['S8']]);v=list(map(int,r['corrections']));assert v[1]==v[2]
N,M,S=map(int,[r['N'],r['M'],r['S']]);assert (N,M,S)==(N0+v[0],M0+2*v[1]+v[3],S0+2*v[4]+v[5])
mu=F(M,4*N);V=F(N*S-M*M,16*N*N);assert mu==F(q['meanExact']) and V==F(q['varianceExact']) and q['groundUpperTicks']==-22518351230264
old=json.load(open(c/'optimization.json'))['optimized'];assert F(M0,4*N0)==F(old['meanExact']) and F(N0*S0-M0*M0,16*N0*N0)==F(old['varianceExact'])
open('parent-exact.txt','w').write(f'{N}\n{M}\n{S}\n')
open('parent-exact.json','w').write(json.dumps({'N8':str(N),'M8':str(M),'S8':str(S),'meanExact':str(mu),'varianceExact':str(V)},indent=2)+'\n')
