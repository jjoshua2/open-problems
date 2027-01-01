"""Check local degree inequalities and every finite separation, Pauli totals."""
from verify import graphs, check, F, csv, sys, Path
from itertools import product

def loss(d,k,e,l):
    return 2/(F(d-k,k)+F(e-l,l))

def two(d):
    return F(1,2*(d-1))

def three(d):
    return {3:F(8,15),4:F(1,3)}[d]

def certify(index):
    for a,b in product([3,4],repeat=2):
        check(loss(a,1,b,1)<=two(a)+two(b)<=three(a)+three(b))
    for a,b,c in product([3,4],repeat=3):
        check(loss(a,1,b,2)+loss(b,2,c,1)<=three(a)+three(b)+three(c))
    rows={r['instance']:F(r['raw_upper']) for r in csv.DictReader(
          Path(__file__).with_name('results.csv').read_text().splitlines())}
    actual=graphs(index)
    check(rows.keys()==actual.keys())
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow('instance two_floor three_floor three_gap_site'.split())
    for name,(n,edges,adj,signs) in actual.items():
        check(set(map(len,adj))<={3,4})
        check(all(not adj[x]&adj[y] for x,y in edges))
        pair,trip=(-len(edges)-sum(charge(len(row)) for row in adj) for charge in [two,three])
        check(rows[name]<trip<pair)
        out.writerow([name,pair,trip,(trip-rows[name])/(4*n)])

if __name__=='__main__':
    certify(sys.argv[1])
