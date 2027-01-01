"""Exact postfreeze comparison of two separately frozen new target native evaluations."""
from congruence import *
import subprocess
A=Path('../qdot_N3_w028_dimensionless_transfer_author');P=Path('.')
def req(x,m):
 if not x:raise ValueError(m)
def verify(d,n,h):
 req(sha(d/n)==h,n+' exact hash');subprocess.run(['sha256sum','-c',n],cwd=d,stdout=subprocess.DEVNULL,check=True)
verify(A,'PRECOMPARE.sha256','e870aed51d855b123e101be94f9a9f149f8d387b37ffcf0ac7d2b0097629d464')
verify(A,'FINAL-INDEPENDENT.sha256','425c92ec6b211178eca6106e49278c765e9b2edffe2b2248549dd5628ddb4e9b')
verify(P,'PRECOMPARE.sha256','c86d977ae12fa57507c7bd953d136d518ee0f7dfd94dd8a1fc0db2d788117d03')
verify(P,'FINAL-INDEPENDENT.sha256','8f99727ad25594b578978efe5b3cf3916e843bb0f7523f1d67bbe9c70b68182b')
for d,n,h in [(A,'RESULT.json','a6709f559c4357ad6618c0df55d36dee533014893decaf488de4af901dc13976'),(A,'PSEUDO.json','30bee3abf58fdf1f84b2ca1c9f02f181a79ed5eb0f5c0844c3739ef3eed325e0'),(A,'BETA.json','265c22b6e98c48eea1697bf566821d11995a35d080a8f412671d9b5a6345c62e'),(A,'BLOCK-L0.json','ed37f4866a28801a806634038ec13e17c621b56d90eb32098a11172d88f97c47'),(A,'BLOCK-L2.json','5681098e414e70f4f410654ca88958fd532c31edcb07be63b0b3504e5c53d450'),(P,'RESULT.json','01ab94c1ed204174f13933f4554357a2b6cada0d6c204d3b508a8966a0d16ff4'),(P,'TARGET-BETA.json','18f839e02eea646e9a1cca8fbca9171c8de550fafceb186f6b076a3f254c3fea'),(P,'TARGET-L0.json','5a5e151e8a0de11b64d0a4a21a970e16cb67821e39cd4cf5df53438186b47c7e'),(P,'TARGET-L2.json','d88327b4a920510ab4058f1a9b2c37144482779a65d2712e200f41bdd4642046')]:req(sha(d/n)==h,n)
for f in ('official-main.json','official-pin.json','CLAIM.md','AUDIT.json','COORDINATOR-PINS.txt','COORDINATOR-START.txt'):req((A/f).read_bytes()==(P/f).read_bytes(),f+' identical')
for f in ('DESIGN.md','INDEPENDENT.md','SOURCE-PINS.txt'):req((A/'design'/f).read_bytes()==(P/f).read_bytes(),f+' identical')
for f in (P/'sources').iterdir():req((A/'design'/'sources'/f.name).read_bytes()==f.read_bytes(),'prior source '+f.name)
# Exact same target source and prior raw spin argument. Compare both independent exact redivisions.
a=ldj(A/'PSEUDO.json');b=ldj(P/'PSEUDO-TARGET.json')
req(list(map(int,a['N']))==list(map(int,b['N'])) and list(map(int,a['H']))==list(map(int,b['H'])),'raw pseudo N H')
req(list(map(F,a['ratio']))==[F(b['lo']),F(b['hi'])] and a['ticks']==b['ticks']==[2283659702368744,2283659702368745],'exact ratio/ticks')
ba=ldj(A/'BETA.json');bp=ldj(P/'TARGET-BETA.json')
omega=F(7,25);req(F(ba['omega'])==F(bp['omega'])==omega and F(ba['delta'])==F(bp['delta'])==F(3,16) and bp['relative_shell']==10,'fixed source exterior')
for key in ('pi','gamma','mu','slope','condition','beta'):req(ov(ba[key],bp[key]),'target directed '+key)
req(ba['condition'][0]>0 and bp['condition'][0]>0 and F(ba['free'][0],S)==F(ba['free'][1],S)==F(bp['free'])==13*omega,'slope and free')
# Both earlier native donor archives and actual matched controls remain separate.
AD=A/'DONOR'/'qdot_N3_w0444445_mean_square_author_prelock';PD=P/'DONOR'/'qdot_N3_w0444445_mean_square_peer_fresh'
verify(AD,'PRECOMPARE.sha256','77155482f2415bc0f3b3d70aea70a098279a50e37e696dddec8a9aa34df64d08')
verify(PD,'PRECOMPARE.sha256','72e4f6cc3d80974f133eb0597a4c410f7a83e281d5709cd044ba1bfc990bf837')
verify(PD,'FINAL-INDEPENDENT.sha256','41463e8a86d8bbe6facb74f2c43266be08a7a2cd009527c98d9549375532030d')
req(sha(A/'DONOR'/'author.tar.zst')=='44e7ca39e8cedf6c6ac015dab2b17e8c905c9fccdd40cbfc05d749731b257a16' and sha(P/'DONOR.tar.zst')=='aff7f221500ba63cfe55ded033c0dd4c3d36d06cb9f3c0af316177ae44324596','native archives')
ac=ldj(A/'DONOR-CONTROL.json');pc=ldj(P/'MATCHED-DIMENSIONLESS.json');req(ac['status']=='PASS' and pc['donor_only'],'matched controls PASS')
oldA=ldj(AD/'BETA.json');oldP=ldj(PD/'BETA.json')
for k in ('pi','gamma','mu','slope','condition','beta'):
 req(ov(ac['poles'][k],oldA[k]) and pc['donor_beta'][k]==oldP[k] and ov(ac['poles'][k],pc['donor_beta'][k]),'donor matched pole '+k)
rawA=ldj(AD/'PRIMITIVES.json');rawP=ldj(PD/'PRIMITIVES.json')
req(Counter(tuple(x) for x in rawA['raw'])==Counter(tuple(x) for x in rawP['raw']) and rawA['signed']==rawP['signed'] and rawA['signed_products']==rawP['signed_products'] and rawA['maps']==[rawP['one'],rawP['two']],'full prior ordered raw')
crosspath=Path('../qdot_N3_w0444445_mean_square_cross_compare/CROSS.json');req(sha(crosspath)=='a9c85ae7d1936805e3e9b7479d207da8b2a63e612110b7f49fb6c08376bb069c','old exact transform')
cross=ldj(crosspath);maps={r['L']:r for r in cross['blocks'] if 'transform_peer_to_author' in r}
summary=[]
for L,n in ((0,13),(2,24)):
 da=ldj(AD/f'BLOCK-L{L}.json');dp=ldj(PD/f'BLOCK-L{L}.json')
 aa=ldj(A/f'BLOCK-L{L}.json');bb=ldj(P/f'TARGET-L{L}.json')
 ca=next(x for x in ac['blocks'] if x['L']==L);cb=next(x for x in pc['blocks'] if x['L']==L)
 req(all(aa[k]==da[k] and ca[k]==da[k] for k in ('N','M','M2')) and all(cb[k]==dp[k] for k in ('N','M','M2','Ninv','basis')),'exact native reconstruction matrices')
 req(ovmat(ca['B'],da['B']) and cb['B_donor']==dp['B'],'matched donor B')
 for ma,mp in [('primary','primary_donor'),('free','free_donor')]:
  req(ca[ma]['ld']['pass_'] and cb[mp]['ld']['pass_'],'matched donor gates')
  req(ovmat(ca[ma]['A'], da['primary' if ma=='primary' else 'free_diagnostic']['A']) and cb[mp]==dp['primary' if ma=='primary' else 'free_diagnostic'],'matched donor A')
 T=cvmat(maps[L]['transform_peer_to_author']);Ti=cvmat(maps[L]['transform_author_to_peer'])
 pp=[{tuple(t[:4]):F(t[4]) for t in x['poly']} for x in dp['basis']]
 ap=[{tuple(k):F(v[0]) for k,v in x[2] if not v[1]} for x in da['basis']]
 req((T,Ti)==transformation(pp,ap),'exact original basis maps recheck')
 NP=cvmat(cb['N']);NA=cvmat(aa['N'])
 req(len(T)==len(NP)==len(NA)==n and trans(NP,T)==NA and trans(NA,Ti)==NP,'N congruence')
 PS=[r['shell'] for r in dp['basis']];AS=[r[0] for r in da['basis']]
 HP=h0(NP,PS,omega);HA=h0(NA,AS,omega)
 req(cvmat(bb['H0'])==HP and trans(HP,T)==HA and trans(HA,Ti)==HP,'H0 exact source scaling')
 req(dp['keys']==da['keys'] and len(dp['keys'])==560 and all(ov(x,y) for x,y in zip(dp['moment1'],da['bank1'])) and all(ov(x,y) for x,y in zip(dp['moment2'],da['bank2'])),'old independent bank overlap')
 for ma,mp in [(aa['M'],cb['M']),(aa['M2'],cb['M2']),(aa['B'],bb['B'])]:
  req(ovmat(congr(mp,T),ma) and ovmat(congr(ma,Ti),mp),'target full matrix congruence')
 # All primary and secondary in both, and forward stored free diagnostics checked against native peer's primary/secondary normalized to same free pole.
 gates=[]
 for mode,ell in [('primary',F('2.284659702368745')),('secondary',F('2.280044656980252' if L==0 else '2.261302838526614'))]:
  pg=bb['gates'][mode];ag=aa[mode]
  req(pg['ld']['pass_'] and ag['ld']['pass_'],'both fixed full gates')
  for q,o in [(pg,bp),(ag,ba)]:req(F(q['gap'][0],S)==F(q['gap'][1],S)==F(o['beta'][0],S)-ell>0,'exact target beta gap')
  for am,kind in [(ag,mode),(aa['free_'+mode],'free_'+mode)]:
   g1=pg['gap'][0];g2=am['gap'][0];req(g2>0 and am['gap'][0]==am['gap'][1] and am['ld']['pass_'],'stored gate positive')
   if kind.startswith('free_'):req(F(g2,S)==13*omega-ell,'free diagnostic gap')
   c=F(S,g1)-F(S,g2)
   corr=[[add(pg['A'][i][j],scale(bb['B'][i][j],c)) for j in range(n)]for i in range(n)]
   back=[[sub(am['A'][i][j],scale(aa['B'][i][j],c)) for j in range(n)]for i in range(n)]
   req(ovmat(congr(corr,T),am['A']) and ovmat(congr(back,Ti),pg['A']),'pole-normalized congruence '+kind)
   for q in (pg,am):
    piv=ld(q['A']);st=q['ld']['pivots'];req(len(st)==n and all(x[0]>0 for x in st) and all(ov(x,y) for x,y in zip(piv,st)),'independent LDL check stored mode')
   gates.append({'mode':kind,'threshold':ell,'pole_correction':c,'author_min_pivot':F(min(x[0] for x in am['ld']['pivots']),S),'peer_min_primary_or_secondary_pivot':F(min(x[0] for x in pg['ld']['pivots']),S),'comparison':'peer stored physical pole shifted to corresponding author pole; author free diagnostic only, no new peer free evaluation'})
 summary.append({'L':L,'dimension':n,'M_M2_B_congruence':'PASS both ways','N_H0_exact':'PASS','gates':gates})
# Exact already inherited source bounds; no new target integration or new spectral trial.
Uq=F('2.283659702368745');Lq=F('2.276392075773553');U0=F('2.232169955439544');L0=F('2.1496106')
ell=F('2.284659702368745');other={'L0_even':ell,'L2':ell,'other_L1':F('2.333857840967529'),'high_L_and_L0_odd_doublet':F('2.397582417097251'),'COM_excited':F('2.4296106')}
req(all(x>Uq for x in other.values()) and F('2.579563529780002')>F('2.394787256593482') and F('2.397582417097251')>F('2.394787256593482'),'all competing sectors and unique quartet')
out={'status':'FULL PASS','source':'168bd1f8022dfc3d24c6d3b4f17c855a33a78eac','independent_blind_native_target_evaluations':True,'source_prior_raw_exact':True,'matched_donor_native_controls':'PASS','raw_ordered_groups':[264,69696,768,589824],'blocks':summary,'first_gap':[Lq-U0,Uq-L0],'first_energy_interval':[Lq,Uq],'first_identity':'S=3/2, L=0, COM-ground, reflection odd, one spatial copy and four full spin states','ground':'S=1/2, L=±1, COM0, exactly four full spin-angular states','competing_floors':other,'scope':'both independent native physical primary+secondary PASS; forward free diagnostics also positive and checked by exact pole-normalized comparison against stored independent physical matrices, not separately run in peer. No new integrals or target rerun, only exact archived comparison. No new ground endpoint.'}
Path('COMPARISON/CROSSCOMPARE.json').write_text(json.dumps(out,default=str,indent=2,sort_keys=True)+'\n')
print(out['status'],out['first_identity'],[str(x) for x in out['first_gap']])
