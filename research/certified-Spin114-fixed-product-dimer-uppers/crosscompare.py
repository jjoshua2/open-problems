import csv, json, hashlib, pathlib, sys, collections
from fractions import Fraction as Q

base, peer_dir, repo, out = map(pathlib.Path, sys.argv[1:])
sha=lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
assert sha(base/'A/TARGET-FINAL.sha256')=='9d166d21292d9a2654b35b5d17d766b3d8acbb2d2380e1e6784b2daaf7b49a78'
assert sha(base/'B/TARGET-FINAL.sha256')=='fa4e2e3cbeea71fb83e7eb6edda1d4ed348a16f0b06af57ac7d60799fffe0839'
assert sha(peer_dir/'A-CANONICAL-ROWS.json')=='d00e84ab96cd9518673a75f543d43947303088be75cd1e8c319fdc8252eba641'
assert sha(peer_dir/'B-CANONICAL-ROWS.json')=='b310c6c5d6a0976730921ea2daafb8fdd5dca233479e835f15dbd4bc3c2f8ad2'
assert sha(peer_dir/'A-REVIEW.md')=='2051bd05921e883564030d52323b61f8620e8b5e7dd3ea9e5875b2a19881cc88'
assert sha(peer_dir/'B-REVIEW.md')=='c156a5f4e2015e44eaea4a501a2860a4d36378968ea8187f0398ca6d7b95c8ea'
def gitsha(p):
    raw=p.read_bytes();return hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
lowerfile=repo/'BEST_CERTIFIED_LOWER_BOUNDS.csv';upperfile=repo/'CERTIFIED_FINITE_VARIATIONAL_UPPERS.md'
assert gitsha(lowerfile)=='ec0a73c1bf4349ba2e0a517f56465337e74f8018'
assert gitsha(upperfile)=='adf228a3708544dd69ff64c4533ca24f143d0532'
lb={r['instance']:r for r in csv.DictReader(lowerfile.open())}; prior=upperfile.read_text().splitlines()
a,b=[[json.loads(s) for s in (base/l/'TARGET.jsonl').read_text().splitlines() if json.loads(s)['event']=='row'] for l in ('A','B')]
pa=json.loads((peer_dir/'A-CANONICAL-ROWS.json').read_text());pb=json.loads((peer_dir/'B-CANONICAL-ROWS.json').read_text());pb=[dict(zip(pb['schema'],r)) for r in pb['rows']]
assert len(a)==len(b)==len(pa)==len(pb)==114
out.mkdir(exist_ok=True,parents=True); rows=[]; count=edges=terms=0; comparisons=[]; gauge_differences=[]
for x,y,z,t in zip(a,b,pa,pb):
    i=x['id']; assert i==y['id']==z['id']==t['id']
    assert all(x[k]==y[k] for k in x if k not in ('gauge_seam_counts','source_graph_stream_sha256'))
    assert set(x)==set(y)
    family=collections.Counter(e[0] for e in x['graph']['edges']); assert set(x['gauge_seam_counts'])==set(y['gauge_seam_counts'])==set(family)
    assert all(0<=v<=family[k] for k,v in x['gauge_seam_counts'].items())
    assert all(v['seam']+v['nonseam']==v['total']==family[k] for k,v in y['gauge_seam_counts'].items())
    if x['gauge_seam_counts']!={k:v['seam'] for k,v in y['gauge_seam_counts'].items()}: gauge_differences.append(i)
    n=x['N']; E=len(x['graph']['edges']); assert n==z['N']==t['N'] and E==z['E']==t['E']
    assert x['graph_sha256']==z['graph_sha']==t['graph_sha256'] and x['source_git_blob']==z['source_git']==t['source_git']
    assert x['selected']==z['selected']==t['selected'] and x['ties']==z['ties']==t['ties']
    assert {v['name']:v['E_total'] for v in x['candidates']}==z['candidate_totals']
    assert Q(x['upper_total'])==Q(z['upper_total'])==Q(t['upper_total_pauli'])
    assert Q(x['upper_Pauli_site'])==Q(z['upper_Pauli_site'])==Q(t['upper_per_site_pauli'])
    assert Q(x['upper_SS_site'])==Q(z['upper_SS_site'])==Q(t['upper_per_site_SS'])
    u=Q(x['upper_SS_site']); raw=Q(x['upper_total']); l=Q(lb[i]['physical_lower_exact']);raw_l=Q(lb[i]['storage_total_lower_exact']);
    assert raw==4*n*u and raw_l==4*n*l and l<=u<0 and Q(t['prior_lower_total_pauli'])<=raw
    assert not any(s.startswith('| '+i+' |') or s.startswith('| '+i+' historical |') for s in prior)
    count+=len(x['candidates']);edges+=E;terms+=E*len(x['candidates']);gap=(u-l)/abs(u)
    rows.append([i,n,E,x['source_git_blob'],x['graph_sha256'],x['selected'],str(u),str(raw),str(l),str(raw_l),str(gap)])
    comparisons.append(gap)
assert len({r[0] for r in rows})==114 and (count,edges,terms)==(476,47782,192768)
header=['instance','N','edges','official_git_blob','graph_sha256','selected','upper_SS_site','upper_raw_Pauli_total','lower_SS_site','lower_raw_Pauli_total','worst_relative_deficit']
with (out/'ROWS.csv').open('w',newline='') as f:
    w=csv.writer(f,lineterminator='\n');w.writerow(header);w.writerows(rows)
summary={'status':'PASS','rows':114,'candidates':count,'edges':edges,'candidate_edge_contributions':terms,'selected':dict(collections.Counter(r[5] for r in rows)),'by_family':dict(collections.Counter(r[0].split('/')[0] for r in rows)),'exact_equal':sum(x==0 for x in comparisons),'relative_deficit_le_10pct':sum(x<=Q(1,10) for x in comparisons),'median_relative_deficit':str((sorted(comparisons)[56]+sorted(comparisons)[57])/2),'lower_blob':gitsha(lowerfile),'upper_blob':gitsha(upperfile),'row_csv_sha256':sha(out/'ROWS.csv'),'gauge_seam_difference_ids':gauge_differences}
(out/'CROSSCOMPARE.json').write_text(json.dumps(summary,indent=2,sort_keys=True)+'\n');print(json.dumps(summary,sort_keys=True))
