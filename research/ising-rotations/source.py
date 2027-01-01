"""Verify the archived literal source and fixed product controls, using only stdlib."""
import csv, hashlib, json, sys, tarfile
from fractions import Fraction as F
from pathlib import Path
from math import isqrt

def check(p, msg="control mismatch"):
    if not p:
        raise ValueError(msg)

def graph(s):
    edges = sorted((i,j) for i in range(s*s) for j in (i+1,i+s)
                   if j<s*s and (j==i+s or j%s!=0))
    nbr = [{} for _ in range(s*s)]
    for k,(i,j) in enumerate(edges):
        nbr[i][j] = nbr[j][i] = k
    check(len(set(edges)) == 2*s*(s-1) == len(edges))
    return edges, nbr

def inputs(repo):
    repo = Path(repo)
    folder = repo/'research/certified-TFI18-open-fixed-product-uppers'
    fixed, arc = folder/'bounds.csv', folder/'evidence.tar.gz'
    for path,digest in [(fixed,'7bd44a4d7f0680735c8413564ebe57a5ee1593a2251a7c924293650469e94d8d'),
                        (arc,'ade2da55f6b730d69344307045883db41d62972091b1cc9353ca0f1b837f91a7')]:
        check(hashlib.sha256(path.read_bytes()).hexdigest()==digest)
    lower = {r['instance']:r for r in csv.DictReader((repo/'BEST_CERTIFIED_LOWER_BOUNDS.csv').read_text().splitlines())}
    rows = {}
    with tarfile.open(arc) as archive:
        def read(fn):
            return archive.extractfile('TFI18-product-upper-20270101/source/'+fn+'.json').read()
        pins = json.loads(read('SOURCE-PINS'))
        check(pins['official_commit']=='05ae8fd7ab5a4e4baf336d4f658590397ecec1fc')
        for r in csv.DictReader(fixed.read_text().splitlines()):
            name = r['instance']
            short = name.split('/')[1]
            data = read(short)
            digest = hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()
            check([short,digest,hashlib.sha256(data).hexdigest(),len(data)] in pins['source'])
            info = json.loads(data,parse_float=F)
            n,h = info['n_sites'], F(info['params']['h'])
            s = isqrt(n)
            check(digest==r['source_git'] and info['instance_id']==name and h>0)
            check(info['model']=='TFIsing' and info['lattice']=='square' and info['boundary']=='O')
            check(s*s==n==int(r['sites']) and h==F(r['h']) and short.startswith(f'square_{n}_O_') and F(short.split('_')[-1])==h)
            edges,_ = graph(s)
            check(len(edges)==int(r['edges']))
            l = lower[name]
            L = F(l['storage_total_lower_exact'])
            check(l['status_attribution']=='ready' and L==F(r['lower_total'])==n*F(l['physical_lower_exact']))
            Us = []
            for a,b in [(1,1),(3,1)]:
                x,z = F(2*a*b,a*a+b*b), F(a*a-b*b,a*a+b*b)
                Us.append(-sum(z*z for _ in edges)-n*h*x)
            U0 = min(Us)
            check(U0==F(r['upper_total']) and U0/n==F(r['upper_site']) and L<U0<0)
            rows[name] = (s,h,L,U0)
    check(len(rows)==18)
    return rows

if __name__ == '__main__':
    print('PASS', len(inputs(sys.argv[1])), 'literal sources, graphs, both fixed products, active lower rows')
