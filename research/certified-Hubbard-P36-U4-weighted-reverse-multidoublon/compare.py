from pathlib import Path as P
from fractions import Fraction as F
from itertools import combinations
import hashlib,json,subprocess
A=P('../p36_weighted_reverse_actual_author'); B=P('.')
def req(x,m):
 if not x:raise ValueError(m)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text())
def manifest(d,n,w):
 req(sha(d/n)==w,n+' seal');subprocess.run(['sha256sum','-c',n],cwd=d,stdout=subprocess.DEVNULL,check=True)
manifest(A,'PRECOMPARE.sha256','d8490e855de9ca44384da0ffb54bfc95c05c09c4e0a1a2faef4110e971b95d61')
manifest(A,'FINAL-INDEPENDENT.sha256','c09fe0b4680dfab3504e35ae761d1b33ef7351f6eb6b374136e60b673923c08a')
manifest(B,'PRECOMPARE.sha256','3f45419cfd86f9f7943b4113f827ac52740022299e98cf25ac8b9f8d44500e25')
manifest(B,'PRELOCK.sha256','dde3871aa758954c019a8281c343af4a3ee0b4dd6e9082f0bece48eade7fc89f')
manifest(B,'TERMINAL.sha256','8811953bbc56e9d8c773cd84208a982c8ab98dee96b3790fd6fa1d0863620596')
for p,n,w in [(A,'RESULT.json','5b33aea18df1a58702292fc37aaa5423a582be8e17c74285970441b65244b1d0'),(A,'D1-ROWS.json','bb7a1bcff9ca12854c4fb63190c10a8d0d7fd3378287aa5bea6aa4d0931d8a70'),(A,'D2-MASKS.bin','ba7aca3f623900b81dcd5e431f979f21d6612638e822030bc329fb1d398b1a05'),(B,'RESULT.json','329ae4bd0ec4dfc5d18495af9d86f50662d9e3973026de161042fe1917657137'),(B,'GEOMETRY.json','5ecdf259017ba764fa4eb5929837027a665578a99bdb008a8698a52bdeb7d71b'),(B,'SIGNED-GRAPH.json','2bd2d0c60c1b3320b31f160dc23a198dae545063e96cc0495db22666492545f1')]:
 req(sha(p/n)==w,n+' seal')
for p,q in [('302888552fcf444889479aa0fd84575a694c00e4','ACTUAL-SOURCE.json'),('CLAIM.md','CLAIM.md'),('AUDIT.json','AUDIT.json'),('cfe2ae31cc21fb3b58a17cbfa2a896a97ea53a40','PRIOR-PINS/active-shell-RESULT.md'),('37b47f4cb6d88ccdf56753ae7784160f43443e7a','PRIOR-PINS/D0-RESULT.md'),('PRIOR-MULTIDOUBLON.md','PRIOR-RESULT.md'),('design/DESIGN.md','DESIGN.md'),('design/INDEPENDENT.md','INDEPENDENT.md')]:
 req((A/p).read_bytes()==(B/q).read_bytes(),p+' same input')
a=read(A/'RESULT.json');b=read(B/'RESULT.json');g=read(B/'GEOMETRY.json');s=read(B/'SIGNED-GRAPH.json')
for ka,kb in [('C','C12'),('prior_C','prior_C12'),('coarse_C','coarse_C12'),('delta','delta'),('p','p_new'),('prior_p','p_prior'),('coarse_p','p_coarse'),('gain','gain_prior'),('primary','primary'),('secondary','secondary')]:req(a[ka]==b[kb],ka+' exact')
req(b['C10']==180 and b['low_floor']==-16 and b['U']==str(F('-30.0625093822')) and b['L_context']==str(F('-31.30038')),'prior fixed premises')
req(a['C_adj']==364 and a['C_non']==212 and b['C12']==364,'common conservative cap')
req(a['D1_count']==g['D1_total']==1260 and a['D2_count']==g['D2_total']==353430 and a['D2_hist']==g['D2_label_hist'],'geometry totals')
req(a['oriented_count']==g['forward_count']==g['reverse_count']==161568 and a['forward_r_hist']==g['forward_hist']==g['reverse_channel_hist'],'forward and reverse totals')
req(a['edges']==s['edges'] and a['seams']==[r['bond'] for r in s['receipts'] if r['seam']],'all72/12 graph')
arows=read(A/'D1-ROWS.json');brows=g['D1_rows'];ad={(r[0],r[1]):r for r in arows};req(len(ad)==len(arows)==len(brows)==1260,'D1 unique')
for h,d,adj,E,inc,C,local in brows:
 aa=ad.pop((h,d));hist=[local.get(str(x),0) for x in range(1,5)]
 req(aa==[h,d,adj,E,inc,2*sum((i+1)*n for i,n in enumerate(hist)),*hist],'complete D1 row')
 req(F(C)==F(4*(1+adj)*(2*E+34),4)+2*inc,'peer block bound')
req(not ad,'D1 no missing')
# Reindex full stored D2 byte output without any fresh target execution. Author uses lex sorted holes then remaining sorted doubs; peer uses reversed four-set and six selections.
def rankpair(a,b,n):return a*(2*n-a-1)//2+b-a-1
ab=(A/'D2-MASKS.bin').read_bytes();bb=(B/'D2-REVERSE-COUNTS.bin').read_bytes()
req(len(ab)==len(bb)==353430,'D2 length')
seen=bytearray(len(ab));edges={tuple(e) for e in s['edges']};cnt=0; mask_channel_count=0
for four in combinations(reversed(range(36)),4):
 for h0 in combinations(four,2):
  h=sorted(h0);d=sorted(x for x in four if x not in h0)
  di=[x-sum(y<x for y in h) for x in d]
  k=rankpair(*h,36)*561+rankpair(*di,34)
  req(not seen[k],'D2 index unique');seen[k]=1
  ma=ab[k];req(ma.bit_count()==bb[cnt],'all stored D2 counts agree')
  # Interpret author frozen mask labels against peer frozen graph, rather than reevaluate target.
  expected=sum(1<<(2*i+j) for i,u in enumerate(h) for j,v in enumerate(d) if tuple(sorted((u,v))) in edges)
  req(ma==expected,'all author mask labels match frozen peer graph')
  mask_channel_count+=ma.bit_count();cnt+=1
req(all(seen) and cnt==353430 and mask_channel_count==161568,'D2 full bijection')
# Derive per-orientation Gram exactly from recorded signed amplitudes/outcome hashes. Same-spin rows identically Pauli blocked.
G=[[0,0,0,0],[0,1,-1,0],[0,-1,1,0],[0,0,0,0]]
req(set(a['oriented_gram'])==set(a['signed_counts'])=={str(tuple(e)) for e in s['edges']},'all bond rows')
mut=0
for rec in s['receipts']:
 i,j=rec['bond'];key=str((i,j));cc=rec['checks'];aa=a['signed_counts'][key]
 req(len(cc)==8 and sum(x[4]!=0 for x in cc)==aa['allowed']==4 and sum(x[4]==0 for x in cc)==aa['blocked']==4 and aa['seam']==rec['seam'],'same signed occupancy counts')
 for orient in ((i,j),(j,i)):
  # opposite spin input rows are sp=0,1 in peer receipt; exactly one legal spin per direction.
  m=[]
  for spin in (0,1):
   legal=[z for z in cc if z[0]==spin and tuple(z[1:3])==orient and z[4]]
   req(len(legal)==1,'one legal orbital per oriented opposite row');m.append(legal[0])
  req(m[0][5]==m[1][5] and m[0][4]*m[1][4]==-1 and m[0][4]**2==m[1][4]**2==1,'frozen signed exact oriented Gram')
 req(a['oriented_gram'][key]==G and aa['per_direction']==[2,2],'actual author Gram and peer derived raw')
 if rec['seam']:mut+=aa['mutations_rejected']
req(mut==s['mutated_seam_rejected']==48,'seam mutation total')
req(sum(x['mutations_rejected'] for x in a['signed_counts'].values())==288,'author all allowed mutations')
pg=read(B/'GENERIC.json');wg=read(B/'WEIGHTED-GENERIC.json')
req(all(x==G for x in wg['grams'].values()),'peer generic Gram')
for k in range(1,5):
 req([2*F(x) for x in pg['star'][str(k)]['pivots']]==[F(x) for x in a['star_pivots'][str(k)]],'star exact scale')
req(all(F(x)==0 for x in pg['star']['0']['pivots']) and all(F(x)==2 for x in a['star_pivots']['0']),'valid k0 difference')
out={'status':'FULL PASS','blind_peer':True,'source_claim_audit_prior_bytes_exact':True,'all_D1_rows':1260,'all_D2_reindexed_counts':353430,'all_author_mask_labels_match_frozen_peer_graph':353430,'forward_reverse_channels':161568,'all_actual_signed_bonds':72,'seams':12,'all_actual_oriented_Gram_from_peer_raw':144,'signed_blocked_allowed_each':288,'seam_mutations_both':48,'author_all_mutations':288,'peer_generic_wrong_sign_mutations':pg['CAR']['wrong_sign_rejected'],'star_k1_4_scale_exact':True,'k0_both_valid':True,'C':364,'p':b['p_new'],'prior_p':b['p_prior'],'gain':b['gain_prior'],'gates':[True,True],'scope':'fixed finite P36 U4 all-ground event D>=2, not energy/mean/phase/D>=3. Separate source-only and outer setup stops retained; no physics rerun. Author amplitude signs aggregate and actual Gram, not per-hop raw; peer raw all signed amplitude hashes derives Gram. Both actual source and proof match.'}
(B/'COMPARISON/CROSSCOMPARE.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
print(json.dumps(out))
