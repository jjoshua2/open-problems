from fractions import Fraction as F
from pathlib import Path
import json,hashlib
P=Path('.');A=Path('COMPARISON');S=10**60
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):return json.loads(p.read_text())
def tup(k):return tuple(tup(x) if isinstance(x,list) else x for x in k)
def iv(v):return tuple(map(F,v))
def ticks(v):return tuple(F(x,S) for x in v)
def ol(x,y):return max(x[0],y[0])<=min(x[1],y[1])
for fn,h in [('PRECOMPARE.sha256','9bac6ac9928d8635042ebce2cba64a54c613d99588106b9f8fc52341ebaa0e90'),('FINAL-INDEPENDENT.sha256','679537ac989fef66b87d5794d0a5cd85cebb28dd2c0f48ed3ad0123f4051614f'),('RESULT.json','c6b7e4c272defaf77b23d6796bc3ecc7648f67f2c97d0c7edb8fbb20f14c0dc6'),('MATRIX.json','b55240d2c9b8aa7fd705fdaab928336b9157b306977764d54180e20f485d4b5c'),('OLD-PARENT.json','dfe76e564b91704cf967aca350ac2b4281560fa430e1d839a1a8ec5713a7f346')]:assert sha(A/fn)==h
assert sha(P/'PRECOMPARE.sha256')=='ee2549690a099971113023f4ba20b793975118af8c3332162303c0d1203cc4d2' and sha(P/'RESULT.json')=='205db7b9249052fcfb26fb406600a719ef3426023ba6692e1237ca13a8dbe757'
for name in ['official-live.json','STU.table.dat','STU-old-upper.json','STU-radial-peer.md','STU-union-peer.md','STU-orbital-peer.md','Q.json','RADIAL-PINS.json','PROPOSAL.sha256']:
 assert (A/'source'/name).read_bytes()==(P/'DESIGN/inputs'/name).read_bytes()
assert (A/'ACTUAL-CLAIM.md').read_bytes()==(P/'CLAIM.md').read_bytes() and (A/'ACTUAL-AUDIT.json').read_bytes()==(P/'CLAIM-AUDIT.json').read_bytes()
assert (A/'source/RADIAL-PROFILES.json').read_bytes()==(P/'DONOR/RESTORE/RADIAL-PROFILES.json').read_bytes() and (A/'source/FINAL.sha256').read_bytes()==(P/'DONOR/RESTORE/FINAL.sha256').read_bytes()
assert sha(P/'DONOR/evidence.tar.zst')=='06bd7600d3f9ba2def343429e8993cc3bde20f91490c3756509feaba700db1d7' and sha(A/'source/RADIAL-PROFILES.json')=='ec8dd76021d19942390cdeac5a36f4a72b4ee293dd8995978db78fe30eccd50a'
p=load(P/'RESULT.json');a=load(A/'MATRIX.json');ar=load(A/'RESULT.json');old=load(A/'OLD-PARENT.json');po=load(P/'OLD-PARENT.json');q=load(P/'DESIGN/inputs/Q.json');assert p['q']==q['q']
g={tup(k):F(v) for k,v in p['rows']['G']};ag={tup(k):F(v) for k,v in a['norm_rows']};assert g==ag and len(g)==13
H={tup(k):ticks(v) for k,v in p['rows']['H']};R={tup(k):ticks(v) for k,v in p['rows']['R']}
AH={tup(r['key']):r for r in a['onebody_rows']};AR={tup(r['key']):r for r in a['radial_rows']}
assert H.keys()==AH.keys() and R.keys()==AR.keys() and len(H)==13 and len(R)==43
assert all(ol(v,iv(AH[k]['bounds'])) and F(AH[k]['norm'])==g[k[:2]] for k,v in H.items())
assert all(ol(v,iv(AR[k]['bounds'])) for k,v in R.items())
HC={tup(k):v for k,v in p['rows']['Hchunks']};RC={tup(k):v for k,v in p['rows']['Rchunks']};den=p['rows']['normalization']
assert den==load(A/'source/RADIAL-PROFILES.json')['normmax']
def valid(rows,expected):
 assert [r[0] for r in rows]==expected and all(len(r)==4 and r[1]<=r[2] and len(r[3])==64 and all(c in '0123456789abcdef' for c in r[3]) for r in rows)
 return tuple(F(sum(r[i] for r in rows),S) for i in (1,2))
fw=list(range(100,6201,100));rv=list(range(6100,-1,-100));hc=0;hh=0;rc=0
for k,v in H.items():
 pr=HC[k];arow=AH[k]['chunks'];ps=valid(pr,fw);a_s=valid(arow,fw)
 for x,y in zip(pr,arow):
  assert x[0]==y[0] and ol(ticks(x[1:3]),ticks(y[1:3]));hc+=1;hh+=x[3]!=y[3]
 dn=den[k[0]]*den[k[1]];av=iv(AH[k]['bounds'])
 assert ol((v[0]*dn-ps[1],v[1]*dn-ps[0]),(av[0]*dn-a_s[1],av[1]*dn-a_s[0]))
for k,v in R.items():
 pr=RC[k];arow=AR[k]['chunks'];ps=valid(pr,rv);a_s=valid(arow,fw)
 dn=4000
 for pair in k[:2]:
  for j in pair:dn*=den[j]
 assert ol(tuple(x/dn for x in ps),v) and ol(tuple(x/dn for x in a_s),iv(AR[k]['bounds'])) and ol(tuple(x/dn for x in ps),tuple(x/dn for x in a_s));rc+=len(pr)+len(arow)
pg=[[F(x) for x in row] for row in p['G']];ag=[[F(x) for x in row] for row in a['G']];assert pg==ag and list(map(F,p['pivots']))==list(map(F,a['Gram_pivots'])) and all(F(x)>0 for x in p['pivots'])
ph=[[ticks(x) for x in row] for row in p['H']];ah=[[iv(x) for x in row] for row in a['H']]
assert all(ol(ph[i][j],ah[i][j]) and ph[i][j]==ph[j][i] and ah[i][j]==ah[j][i] for i in range(6) for j in range(6))
norm=F(p['norm']);assert norm==F(ar['norm'])>0
assert F(po['norm'])==F(old['norm']) and ol(ticks(po['E']),iv(old['E']))
for k in ['J','K','onebody_s','onebody_p','E']:assert ol(ticks(po[k]),iv(old[k]))
po_raw=load(P/'OLD-PARENT-RAW.json')
for fld in ['G','H','R','Hchunks','Rchunks']:
 pp={tup(k):v for k,v in po_raw[fld]};full={tup(k):v for k,v in p['rows'][fld]};assert all(full[k]==v for k,v in pp.items())
for fld,rows in [('onebody_rows',AH),('radial_rows',AR)]:assert all(rows[tup(r['key'])]==r for r in old[fld])
# Recontract both independently frozen full matrices using interval linear combination from fixed q.
x=[F(v,q['denominator']) for v in q['q']]
assert sum(x[i]*x[j]*pg[i][j] for i in range(6) for j in range(6))==norm
def contraction(mat):
 lo=hi=F(0)
 for i in range(6):
  for j in range(6):
   c=x[i]*x[j];t=sorted(v*c for v in mat[i][j]);lo+=t[0];hi+=t[1]
 return lo/norm,hi/norm
aee,pee=contraction(ah),contraction(ph);assert ol(aee,pee) and ol(pee,iv(p['trial_interval'])) and ol(aee,iv(ar['trial_interval']))
assert iv(p['trial_interval'])==iv(ar['trial_interval']) and p['primary']==ar['primary'] and p['secondary']==ar['secondary'] and p['primary'] and p['secondary']
u=max(F(p['trial_interval'][1]),F(ar['trial_interval'][1]));inc=min(F(p['parent_interval'][0]),F(ar['old_same_state_interval'][0]))-u
gain=F('-.700103705541')-u
assert u<=F('-.710000') and gain>=F('.005') and inc>0
assert F(p['nonP_separation_lower'])==F(ar['nonP_separation_lower'])==F('-.699969')-u and F(p['gap_upper'])==F(ar['gap_upper'])==u-F('-.915104')
out={'status':'FULL EQUIVALENCE / PRIMARY AND SECONDARY PASS','basis_norm_rows':13,'H_rows':13,'R_rows':43,'each_row_cells':6200,'H_chunk_overlaps':hc,'H_chunk_hash_differences':hh,'R_chunks_both':rc,'R_method':'prefix versus independent reverse suffix, full sums overlap; differing chunk pair allocations not expected to match','matrix_entries':36,'Gram_pivots':6,'exact_q_and_donor_profiles':True,'old_cache_byte_identity_each':True,'old_parent_overlap':True,'q_norm':str(norm),'author_contraction':list(map(str,aee)),'peer_contraction':list(map(str,pee)),'identical_outward_12digit_interval':p['trial_interval'],'conservative_U':str(u),'old_archived_gain':str(gain),'incremental_gain_lower':str(inc),'nonP_gap_lower':p['nonP_separation_lower'],'first_triplet_gap_upper':p['gap_upper'],'genuinely_blind_peer_before_PRECOMPARE':True,'no_spin_multiplicity_claim':True}
(A/'CROSSCOMPARE.json').write_text(json.dumps(out,sort_keys=True,indent=2)+'\n');print(json.dumps(out,sort_keys=True))
