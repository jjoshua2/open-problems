from fractions import Fraction as F
import json,hashlib
from pathlib import Path
peer=Path('../Hminus_angular_LiH_peer_fresh')
author=Path('../Hminus_angular_LiH_author_fresh')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def ck(c,m):
 if not c:raise ValueError(m)
expected={'RESULT.json':'3fc3051e80794fcc41d38b971b2ea4a640c136169cde2a851914dbb33b55227c','FINAL.sha256':'c40e8cdb1bd869c46dba276cd28ccf79e9b9e3c438e37ec638c60931c972077a','matrices.json':'ca1e225477baadcf7baf8bce9101da4e8226faf6805220fecf3db81bc381af93'}
ck(all(sha(author/n)==h for n,h in expected.items()),'author hashes')
p=json.load(open(peer/'PEER-RESULT.json'));a=json.load(open(author/'RESULT.json'))
m=p['moments'];g=p['gates']
ck(F(m['G'])==F(a['N']) and F(m['H'])==F(a['H']) and F(m['mu'])==F(a['mu']),'exact N/H/mu')
A=json.load(open(author/'matrices.json'))
cnt=0
for line in open(peer/'matrix-replay.jsonl'):
 i,j,G,H=json.loads(line)
 for kind,entry in [('G',G),('H',H)]:
  ck(F(entry)==F(A[kind][i][j])==F(A[kind][j][i]),'matrix pair')
 cnt+=1
ck(cnt==269*270//2,'matrix count')
pairs=[('C_trial','trial_cos'),('C2_trial','trial_cos2'),('p_trial','trial_obtuse'),('var','variance'),('var_direct','residual_direct'),('var_alt','variance_from_H2')]
receipt={}
for i,j in pairs:
 x,y=map(F,m[i]);u,v=map(F,a[j])
 ck(max(x,u)<=min(y,v),'nonoverlapping directed interval '+i)
 receipt[i]={'overlap':True,'author_width':str(v-u),'peer_width':str(y-x),'common_bounds':[str(max(x,u)),str(min(y,v))]}
for i,j in [('C_ground','ground_cos'),('p_ground','ground_obtuse')]:
 ck(list(map(F,g[i]))==list(map(F,a[j])),'final ground endpoints')
ck(F(g['energy_floor_tick'])==F(a['lower']),'floor tick')
mu=F(m['mu']);scale=10**12; q=mu*scale; t=q.numerator//q.denominator
ck(tuple(map(F,a['mu_outward']))==(F(t,scale),F(t+1,scale)),'mu ticks')
ck(g['angular_gate']==a['angular_pass']==False and g['energy_gate']==a['floor_pass']==False and not a['transfer'],'decisions')
for i,j in [('mu','mu'),('residual','residual'),('p','trial_obtuse'),('C','trial_cos'),('V','trial_cos_variance')]:
 ck(g['preconditions'][i]==a['gates'][j],'input gate '+i)
ck(g['C_gate']==a['gates']['ground_cos']==False and g['p_gate']==a['gates']['ground_obtuse']==False,'ground decision')
out={'status':'INDEPENDENT EXACT VERIFICATION PASS; PHYSICAL NONWIN','precompare':sha(peer/'PRECOMPARE.sha256'),'author_hashes':expected,'exact_N_H_mu_equal':True,'matrix_pairs_each_G_H_both_directions_equal':cnt,'intervals':receipt,'same_final_ticks_and_gates':True,'all_input_gates':g['preconditions'],'C_ground':g['C_ground'],'p_ground':g['p_ground'],'energy_floor':g['energy_floor_tick'],'molecular_transfer':False,'historical_margin_unchanged':g['historical_matched'],'active_margin_unchanged':g['current_matched'],'resources':{'peer_wall':p['elapsed'],'peer_RSS_KiB':p['RSS_KiB'],'author':a['resource']}}
Path('COMPARE.json').write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
print('PASS exact matrix all',cnt,'both G/H and both directions; N/H/mu exact equal; all six directed interval pairs overlap; final ticks and gates identical; physical NONWIN.')
