import json,csv,collections,pathlib,sys,hashlib
from fractions import Fraction as Q
arc,inp,registry=map(pathlib.Path,sys.argv[1:]); t=json.loads((inp/'ROWS.json').read_text()); rows=[dict(zip(t['schema'],r)) for r in t['rows']]; twins={x['id']:x for x in json.loads((inp/'SOURCE-TWINS.json').read_text())}; l={x['instance']:x for x in csv.DictReader(registry.open())}; a,b=[{r['id']:r for r in (json.loads(s) for s in (arc/side/'TARGET.jsonl').read_text().splitlines()) if r['event']=='row' and r['id'].startswith('ShastrySutherland/')} for side in ('A','B')]; assert len(a)==len(b)==len(rows)==len(twins)==20
for r in rows:
 i=r['instance'];x,y=a[i],b[i];n=r['N'];g=Q(r['g']);assert x['graph']==y['graph'] and x['graph_sha256']==y['graph_sha256']==r['graph_sha256'];assert x['source_git_blob']==y['source_git_blob']==r['official_git']==twins[i]['old']==twins[i]['current'] and twins[i]['metadata_equal'];assert x['N']==y['N']==n
 nn=set();dm=set();adj=collections.defaultdict(set)
 for typ,u,v,num,den in x['graph']['edges']:
  assert u!=v; edge=tuple(sorted((u,v)));q=Q(num,den)
  if typ=='NN': assert q==g and edge not in nn;nn.add(edge);adj[u].add(v);adj[v].add(u)
  else: assert typ=='D' and q==1 and edge not in dm;dm.add(edge)
 assert len(nn)==2*n and len(dm)==n//2 and nn.isdisjoint(dm) and len(adj)==n and all(len(x)==4 for x in adj.values())
 assert collections.Counter(u for e in dm for u in e)==collections.Counter({u:1 for u in range(n)})
 triangles=set();nc=collections.Counter();dc=collections.Counter()
 for u,v in dm:
  common=adj[u]&adj[v];assert len(common)==2
  for w in common:
   triangles.add(tuple(sorted((u,v,w))));nc[tuple(sorted((u,w)))]+=1;nc[tuple(sorted((v,w)))]+=1;dc[(u,v)]+=1
 assert len(triangles)==n and nc==collections.Counter({e:1 for e in nn}) and dc==collections.Counter({e:2 for e in dm})
 old=Q(r['prior_physical_SS_site']);new=Q(r['new_physical_SS_site']);assert old==Q(l[i]['physical_lower_exact']) and Q(l[i]['storage_total_lower_exact'])==4*n*old;assert g>=Q(1,2) and new==-3*g/4 and new-old==Q(r['gain_SS_site']) and Q(r['new_storage_Pauli_total'])==4*n*new;assert new<=Q(r['upper_SS_site'])==Q(x['upper_SS_site'])==Q(y['upper_SS_site'])
assert sum(Q(r['gain_SS_site'])>0 for r in rows)==19 and sum(Q(r['gain_SS_site'])==0 for r in rows)==1
print('PASS 20 exact graph/source twins, 19 strict gains, matching lower/upper, triangle and star incidence checked independently')
