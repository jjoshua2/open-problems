#!/usr/bin/env python3
"""Crosscompare separately frozen actual A/B outputs, no target re-execution."""
import json,hashlib,gzip,base64,csv,sys
from fractions import Fraction as F
from pathlib import Path
p=Path(__file__).resolve().parent
H=lambda x:hashlib.sha256(x).hexdigest()
enc=lambda x:json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False).encode()
files={'A-result.json':'dd51ca3eb7e9001ee7e8f58f26d97422382e2c63f5a80e307240722b3ea906e7','B-result.json':'3125b66b760cf401dffdc1c7a19df11b75c828b62c9d401834b412c8bd9ab5d5','A-edges.json.gz.b64':'f601ead83190ef77284967dbd7ad0b805e4400d2bc6c4df526f38b1373a01811','A-checker.py':'3c54addac9c39b6540252dac7ea8bb837647b2249ca9d94da5c2d7aa1716796c','B-checker.py':'d13475ce0c97047b647ce798a4baf227d5829527946e570284767786c4764e30'}
for k,v in files.items():assert H((p/k).read_bytes())==v,k
A=json.loads((p/'A-result.json').read_bytes());B=json.loads((p/'B-result.json').read_bytes());E=gzip.decompress(base64.b64decode((p/'A-edges.json.gz.b64').read_bytes()));assert H(E)==A['edge_records_sha']=='27fa39cb602091cc09a4a77acaa455fcf560c0d6a5416badc0af4dfe9660f9ae';ER=json.loads(E)
assert A['norm']==B['summary']['norm']==12 and all(x==[0,0,0] for x in A['single_numerators']) and all(x==[0,0] for x in B['summary']['one_site'].values())
for ij,vals in A['pair_numerators'].items():
 i,j=ij.strip('()').split(', '); b=B['summary']['two_site'][i+','+j];assert [[v,0] for v in vals]==list(b['Pauli_numerators'].values()) and F(sum(vals),12)==F(b['dot'])
assert len(A['results'])==len(B['rows'])==len(ER)==48; bdict={r['id']:r for r in B['rows']}; edict={r['instance']:r['edges'] for r in ER}; assert len(bdict)==len(edict)==48
out=[]; bond_count=0
for a in A['results']:
 iid=a['instance'];b=bdict[iid];edges=edict[iid]; n=a['N'];assert H(enc(edges))==a['edge_sha']; assert n==b['N'] and a['periods']==b['periods'];assert a['official_git']==b['source_git_blob'] and a['official_sha']==b['source_sha256'] and a['graph_sha']==b['graph_sha256'];assert sorted(t[1] for t in a['tiles'])==sorted(b['tiling'])
 assert a['physical_SS_site']==b['upper_SS_site'] and a['raw_Pauli_total']==b['upper_raw_Pauli_total'] and a['current_incumbent']==b['incumbent_SS_site'] and F(b['incumbent_raw_total'])==4*n*F(a['current_incumbent']) and a['gain']==b['gain_SS_site'] and a['family_raw']==b['family_raw'];assert {'STRICT-IMPROVEMENT':'strict','TIE':'tie','NONWIN':'miss'}[a['status']]==b['disposition'];assert [a['counts'][k][c] for k in ('NN','NNN') for c in ('inside','outside')]==[b['counts'][k+'_'+c] for k in ('NN','NNN') for c in ('inside','cross')]
 # Reindex A's complete frozen raw edge records into the independent B tile order
 # and compare the digest B actually emitted. No new optimizer or physical solver.
 at={v:(tuple(k),i) for k,t in a['tiles'] for i,v in enumerate(t)};bt={v:(k,i) for k,t in enumerate(b['tiling']) for i,v in enumerate(t)}; assert len(at)==len(bt)==n
 j2=F(iid.rsplit('_',1)[1]); contractions=[]; total=F(0);distinct=set()
 for fam,i,j,ka,pa,kb,pb,where,raw,weighted in edges:
  assert i<j and (fam,i,j) not in distinct;distinct.add((fam,i,j)); assert at[i]==(tuple(ka),pa) and at[j]==(tuple(kb),pb)
  ti,pi=bt[i];tj,pj=bt[j];assert pi==pa and pj==pb and (ti==tj)==(where=='inside')
  w=F(1) if fam=='NN' else j2;assert fam in ('NN','NNN') and F(weighted)==w*F(raw);total+=F(weighted)
  contractions.append([fam,i,j,w.numerator,w.denominator,ti,pi,tj,pj,raw,weighted])
 contractions.sort(key=lambda x:(x[0],x[1],x[2]));assert H(enc(contractions))==b['edge_contribution_sha256'],iid; assert len(distinct)==4*n and total==F(a['raw_Pauli_total']) and total/(4*n)==F(a['physical_SS_site'])==-F(1,2)+j2/8; assert F(a['active_lower'])<=F(a['physical_SS_site'])
 bond_count+=len(edges);out.append(dict(instance=iid,N=n,official_git=a['official_git'],graph_sha256=a['graph_sha'],old_upper=a['current_incumbent'],trial_upper=a['physical_SS_site'],trial_raw_Pauli_total=a['raw_Pauli_total'],active_lower=a['active_lower'],gain=a['gain'],disposition=b['disposition'],A_edge_sha=a['edge_sha'],B_reindexed_edge_sha=b['edge_contribution_sha256']))
assert len(out)==48 and bond_count==5696
counts={k:sum(r['disposition']==k for r in out) for k in ('strict','tie','miss')};assert counts=={'strict':38,'tie':2,'miss':8}
with (p/'ROWS.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
summary=dict(status='PASS',case_count=48,bond_count=bond_count,norm=12,counts=counts,exact_all_reindexed_edge_digests=True,minimum_strict_gain=str(min(F(r['gain']) for r in out if r['disposition']=='strict')),maximum_strict_gain=str(max(F(r['gain']) for r in out if r['disposition']=='strict')),files=files,rows_sha256=H((p/'ROWS.csv').read_bytes()))
(p/'CROSSCOMPARE.json').write_text(json.dumps(summary,indent=2,sort_keys=True)+'\n');print(json.dumps(summary,sort_keys=True))
