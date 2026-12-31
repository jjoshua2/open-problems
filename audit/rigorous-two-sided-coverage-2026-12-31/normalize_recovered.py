import csv,json,hashlib,sys
from fractions import Fraction as F
from pathlib import Path
base=Path(sys.argv[1])
index=Path(sys.argv[2])
out=Path(sys.argv[3])
rows=json.loads((base/'recovered-census.json').read_text())
sources={x['id']:x['sha'] for x in json.loads((base/'recovered-source.json').read_text())}
low={x['instance']:x for x in csv.DictReader((index/'BEST_CERTIFIED_LOWER_BOUNDS.csv').open())}
sto={a.split()[0]:F(a.split()[1]) for a in (base/'sto8.txt').read_text().splitlines() if a.strip()}
proof=['fa846729378d44c6abd59d3911d0215879d8ce83','51fa4b9e34977005f8da4d5d577fa2a9d40bb1ca']+['456a0886f2ab8fbe54be02c33f6a71370fa88675']*3+['c910422f82e00bdcae5ca4fbc5cca51c416902f6']+['4f035b97c81ec55c4b4a1520fe032dc0aaff3ef3']*2+['e0abb5e93c03e4d60b4baf7832a440f9a06e5b91']*2+['d7d8fed3c7bbac1a6271ed5a262c1ca68bc9b84a']+['e37fae7e09ef985b3edade4784928cf0dc40948f']*8
assert len(rows)==len(proof)==19
with out.open('w') as fh:
 w=csv.writer(fh,lineterminator='\n')
 w.writerow('instance,official_git_blob,registry_lower_total,normalized_lower_total,historical_reported_upper,guarded_upper_total,width_total,normalization_factor,same_binary32_total,same_binary32_physical,evidence_class,proof_blob'.split(','))
 for i,(r,h) in enumerate(zip(rows,proof)):
  k=r['instance'];g=F(low[k]['storage_total_lower_exact']);f=F(low[k]['storage_per_physical_factor']);v=F(r['historical_reported_upper']);guard=k in sto;assert guard==(i>=11)
  l=min(g,sto[k]-F(1,10**12)) if guard else g
  u=v+F(1,10**12) if guard else v
  assert u>=l
  w.writerow([k,sources[k],g,l,v,u,u-l,f,guard,guard,'guarded_historical_nearest_round' if guard else 'historical_explicit_outward',h])
print(hashlib.sha256(out.read_bytes()).hexdigest())
