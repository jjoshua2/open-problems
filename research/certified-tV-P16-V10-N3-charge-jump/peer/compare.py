import json,pathlib,hashlib,subprocess
from fractions import Fraction as F
from itertools import product
P=pathlib.Path(__file__).resolve().parent; A=P.parent/'tV_P16_V10_N3_jump_author'
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
for f,h in [('FINAL.sha256','dc687f6df83f667332407769f445558348891074cc9ebb7c2bbb7db14ba0058d'),('MATRICES.json','5fbeed0159f45f76292d3b30b2d91deaf83b859b3fe291b2922f75d2b50e7c6b'),('MINORS.json','d929163bdbd0be1fafacd2d38df55c0747d3661a60c9d08616ff19f3b81ca682')]:assert sha(A/f)==h
assert subprocess.run(['sha256sum','-c','FINAL.sha256'],cwd=A,stdout=subprocess.DEVNULL).returncode==0
assert subprocess.run(['sha256sum','-c','PRECOMPARE.sha256'],cwd=P,stdout=subprocess.DEVNULL).returncode==0
ap=read(A/'PHYSICAL.json');p=read(P/'graph.json'); v=read(P/'vectors.json');c=read(P/'CERTIFICATE.json');r=read(P/'CONSEQUENCES.json');ar=read(A/'RESULT.json')
assert ap['edges']==p['edges'] and ap['masks']==p['states'] and ap['representatives']==v['reps']
assert ap['diagonals']==[[m,e//10,e] for m,e in p['diag']]
# Complete literal legal transition maps, including directed annihilation/creation site and fermionic sign.
ph=[]
for m,z,h in p['hops']:
 dst=(z&~m).bit_length()-1;src=(m&~z).bit_length()-1
 ph.append([m,z,dst,src,-h,h])
assert sorted(ph)==sorted(ap['hops'])
assert {x['mask']:x['mapped'] for x in ap['translations']}==dict(p['translations'])
shifts=list(product(range(4),repeat=2)); assert ap['translation_group']==[list(x) for x in shifts]
assert ap['perms']==[[((i//4+x)%4)*4+(i%4+y)%4 for i in range(16)] for x,y in shifts]
assert ap['seams']==[[a,b] for a,b in p['edges'] if b-a in [3,12]]
tr=dict(p['translations']);orbits=[]
for i,rep in enumerate(v['reps']):
 for g,(m,sg) in enumerate(tr[rep]):orbits.append([m,i,list(shifts[g]),sg])
assert sorted(orbits)==sorted(ap['orbit_map'])
for k,pk in [('covariance','hop_covariance'),('group_composition','group_checks'),('legal_CAR_hops','hops'),('masks','states'),('occupied_bond_events','diag_events'),('translations','translation_checks')]:assert ap['counts'][k]==c[pk]
mat=read(A/'MATRICES.json');mine=read(A/'MINORS.json');assert len(mat)==len(mine)==16
for k in shifts:
 key=''.join(map(str,k));m=next(x for x in mat if x['momentum']==list(k));d=next(x for x in mine if x['momentum']==list(k));B=read(P/f'B{key}.json');ld=read(P/f'LDL{key}.json')
 assert B==m['B'];assert m['shifted_A']==[[[25*a+(181 if i==j else 0),25*b] for j,(a,b) in enumerate(row)] for i,row in enumerate(B)]
 assert list(map(int,ld['determinants']))==d['pivots'] and d['pass'] is True and all(x>0 for x in d['pivots'])
 print('momentum',k,'all 1225 complex B/A cells and 35 leading determinants identical')
assert list(map(lambda x:x['fraction'],r['left_crossing']))==ar['crossing_mu'];assert list(map(lambda x:x['fraction'],r['right_crossing']))==ar['right_crossing_mu'];assert r['guaranteed_half_plateau_width']['fraction']==ar['half_plateau_min_width'];assert r['guaranteed_open_N4_N12_neighborhood_width']['fraction']==ar['left_N4_interval_min_width'];assert {k:v['fraction'] for k,v in r['N0_3_margins_neighborhood'].items()}==ar['margin_neighborhood']
mu=F(r['left_crossing'][0]['fraction']); E4=F('-6.024374478503');Ls={0:F(0),1:F(-4),2:F(-6),3:F(-181,25)}
assert {str(n):str(l-E4+(4-n)*mu) for n,l in Ls.items()}==ar['margin_at_crossing'];assert r['N3_margin_at_crossing']['fraction']==ar['margin_at_crossing']['3']
print('PASS full literal masks, edges, seams, directed CAR signs, all signed translations/orbit mapping, graph census and all 19,600 B and A entries, all 560 leading determinant prefixes, exact physical consequences')
