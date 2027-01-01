"""After frozen peer PRECOMPARE, compare immutable exact results; no solve."""
from pathlib import Path
import hashlib,json
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
A=Path('../tV_P16_V10_full_charge_hull_author');P=Path('../tV_P16_V10_full_charge_hull_peer')
def need(c,m):
    if not c:raise ValueError(m)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):return json.loads(p.read_text())
def z(x):return(x,0)
def plus(a,b):return(a[0]+b[0],a[1]+b[1])
def mul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def scale(a,k):return(a[0]*k,a[1]*k)
def ph(i):return[(1,0),(0,1),(-1,0),(0,-1)][i%4]
pins={'FINAL.sha256':'c80cbbb3e9873fb36e7de85676ff19ed74b3bb6a272329d79b91f1fb251ccfdf','RESULT.json':'ea355faec4198563e0b50b0203150447031b68f1a152c4e0d94ed3c9b4ad0b08','MATRICES.json':'40610e8cd5a38f482037c6c2a6b11d931bbd04c7c7703efafc58aa0379a66e19','MINORS.json':'40411db28b6660018a9614121a1dba73708bd30340bfe496a896b579ad528e8c','RAYLEIGH.json':'e553f55368568276785444140fef9c42b05b45a66d666565c9baf33414f19e3c'}
for f,s in pins.items():need(sha(A/f)==s,'author pin '+f)
need(sha(P/'PRECOMPARE.sha256')=='28cae50a963bb7a659af07da4b654bbc7896cfd8835b287308ff01f655b6eb50','peer PRECOMPARE')
need(sha(P/'FINAL.sha256')=='3aab4ba035955610bc48d2ceb659782602f36ff1a89e738e0c8a80f90c8dfc3f','peer FINAL')
gs=list(product(range(4),repeat=2))
edges=sorted(set(tuple(sorted((4*x+y,4*((x+dx)%4)+(y+dy)%4))) for x,y in gs for dx,dy in [(1,0),(0,1)]))
seams=sorted([b for b in edges if abs(b[0]//4-b[1]//4)==3 or abs(b[0]%4-b[1]%4)==3])
perms=[[4*((s//4+g[0])%4)+(s%4+g[1])%4 for s in range(16)] for g in gs]
phyd=load(P/'PHYSICAL.json');phys_counts={};rowsN={};mapsN={};orbitsN={}
for p in phyd:
 N=p['N'];a=load(A/f'PHYSICAL-N{N}.json')
 rr={m:dict(R) for m,R in p['rows']};mp={m:{tuple(g):(t,s) for g,t,s in ds} for m,ds in p['translations']}
 oo=p['orbits'];rowsN[N]=rr;mapsN[N]=mp;orbitsN[N]={r:(S,st) for r,S,st in oo}
 need(a['masks']==sorted(rr) and len(rr)==p['masks'],'mask mismatch')
 need([tuple(x) for x in a['edges']]==edges and [tuple(x) for x in a['seams']]==seams and a['perms']==perms and a['gs']==list(map(list,gs)),'literal graph/seams/perms')
 need(a['diagonals']==[[m,R[m]//10,R[m]] for m,R in sorted(rr.items())],'diagonal rows')
 hops=[]
 for m,R in sorted(rr.items()):
  for t,h in R.items():
   if m==t:continue
   i=(m&~t).bit_length()-1;j=(t&~m).bit_length()-1
   hops.append([m,t,j,i,-h,h])
 need(sorted(hops)==sorted(a['hops']),'literal signed hops')
 need(a['reps']==[r for r,S,st in oo],'reps')
 need(a['stabilizers']==[st for r,S,st in oo],'stabilizers')
 orbit_map=[]
 for i,(r,S,st) in enumerate(oo):
  for m in S:
   g=min(g for g,(x,s) in mp[r].items() if x==m);orbit_map.append([m,i,list(g),mp[r][g][1]])
 need(sorted(orbit_map)==sorted(a['orbit_map']),'orbit map/cosets')
 need(a['translations']==[dict(mask=m,mapped=[list(mp[m][g]) for g in gs]) for m in sorted(rr)],'signed translations')
 co=a['counts'];need(co==dict(covariance=p['hop_covariance'],group_composition=p['group_checks'],hops=p['hops'],masks=p['masks'],occupied_events=p['occupied_edges'],orbits=len(oo)),'counts')
 phys_counts[str(N)]=dict(masks=len(rr),hops=len(hops),translations=16*len(rr),orbit_maps=len(rr),reps=len(oo),seams=len(seams),graph_edges=len(edges),group_composition=co['group_composition'],covariance=co['covariance'])
matA=load(A/'MATRICES.json');matP=load(P/'MATRICES.json');minorA=load(A/'MINORS.json');rayA=load(A/'RAYLEIGH.json');blockP=load(P/'EXACT-BLOCKS.json');props=load(P/'PROPOSAL-ONLY.json')
need(all(len(x)==32 for x in (matA,matP,minorA,rayA,blockP,props)),'block count')
mcount=prefixcount=rayrows=0
for a,p,mi,r,u,pr in zip(matA,matP,minorA,rayA,blockP,props):
 N,k=p['N'],p['k'];need(all((x['N'],x['k'])==(N,k) for x in (a,mi,r,u,pr)),'block keys')
 need(a['A']==p['A'] and a['G']==p['gram'] and p['reps']==pr['reps'],'A/G/rep mismatch')
 n=len(p['gram']);mcount+=n*n
 need(mi['pass'] and list(map(int,mi['pivots']))==list(map(int,u['det_prefix'])),'all exact determinant prefixes')
 prefixcount+=len(mi['pivots'])
 ell=pr['lower_numerator']
 M=[[[10**9*x-(ell*p['gram'][i] if i==j else 0),10**9*y] for j,(x,y) in enumerate(row)] for i,row in enumerate(p['A'])]
 need(mi['shifted_M']==M,'shifted exact matrices')
 need(F(r['L'])==F(u['lower']) and F(r['U'])==F(u['upper']) and r['Nnorm']==int(u['norm']) and r['h']==int(u['h']),'exact physical Rayleigh N/h')
 # Deterministic raw q/Hq reconstruction solely from frozen peer maps/proposal
 # (already compared exact N,h prior to PRECOMPARE). No new candidate or solve.
 rows=rowsN[N];maps=mapsN[N];oo=orbitsN[N];v={m:(0,0) for m in rows}
 for rep,c in zip(pr['reps'],pr['q']):
  S,st=oo[rep];w=defaultdict(lambda:(0,0))
  for g,(m,s) in maps[rep].items():w[m]=plus(w[m],scale(ph(-k[0]*g[0]-k[1]*g[1]),s))
  for m,(x,y) in w.items():
   need(x%len(st)==y%len(st)==0,'coset divide')
   v[m]=plus(v[m],mul(c,(x//len(st),y//len(st))))
 H={m:(0,0) for m in rows}
 for m,c in v.items():
  for t,h in rows[m].items():H[t]=plus(H[t],scale(c,h))
 full=[[m,list(v[m]),list(H[m])] for m in sorted(rows)]
 need(full==r['full_q_Hq'],'raw full physical q,Hq rows')
 rayrows+=len(full)
need(mcount==20512 and prefixcount==680 and rayrows==10880,'comparison counts')
a=load(A/'RESULT.json');p=load(P/'RESULT.json');h=p['hull'];ha=a['hull']
need(a['status']=='AUTHOR PASS' and p['scientific_pass'] and a['precision_gate']==p['precision'] and a['all_blocks']==32 and a['all_pivots']==680,'pass gates')
need(all(list(map(F,a['energy_brackets'][str(N)]))==list(map(F,p['E'][N])) for N in (2,3)),'global energy intervals')
need(ha['pass']==h['pass_gate'] and ha['retained']==h['chain'],'hull chain')
need([[*k,*o,'pop' if F(o[0])>0 else 'keep'] for k,o in h['orientations']]==ha['tested'],'strict orientation tests')
need([[i,j,*mu] for i,j,mu in zip(h['chain'],h['chain'][1:],h['slopes'])]==ha['slopes'],'slope intervals')
need([[*k,*o] for k,o in h['omitted']]==ha['omitted_chords'],'omitted chords')
need(a['full_sector_chain']==h['full_sectors'] and a['full_transitions']==[[i,j,*mu] for i,j,mu in zip(h['full_sectors'],h['full_sectors'][1:],h['full_switches'])],'full PH transitions')
# Exact PH reflection check all symmetric endpoint pairs.
S=h['full_switches'];need(all(F(x[0])==40-F(y[1]) and F(x[1])==40-F(y[0]) for x,y in zip(S,S[::-1])),'PH reflected slopes')
result=dict(status='FULL EXACT MATCH',phys=phys_counts,blocks=32,all_A_G_entries=mcount,all_shifted_M_entries=mcount,all_minors=prefixcount,physical_q_Hq_rows=rayrows,all_rayleigh=32,energy_brackets=a['energy_brackets'],orientation_count=len(ha['tested']),omitted_chords=len(ha['omitted_chords']),full_sector_chain=h['full_sectors'],full_transitions=a['full_transitions'],author_pins=pins,peer_PRECOMPARE=sha(P/'PRECOMPARE.sha256'),peer_FINAL=sha(P/'FINAL.sha256'))
Path('COMPARE.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
print('FULL EXACT MATCH',mcount,prefixcount,rayrows)
