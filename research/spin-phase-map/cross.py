import json,glob,numpy as np,collections
D=collections.defaultdict(dict)
for f in glob.glob('out/*.json'):
    r=json.load(open(f)); 
    if r.get('S'): D[r['family'],r['N']][r['param']]=r
def cross(xs,ys):
    return [round(float(xs[i]-ys[i]*(xs[i+1]-xs[i])/(ys[i+1]-ys[i])),3) for i in range(len(xs)-1) if ys[i]*ys[i+1]<0]
for k in sorted(D):
    p=sorted(D[k]); 
    if len(p)<3: continue
    o=[np.log(D[k][q]['S']['omega']/D[k][q]['T']['omega']) for q in p]; g=[D[k][q]['S']['gap']-D[k][q]['T']['gap'] for q in p]
    g1=[D[k][q]['S']['gap']-D[k][q]['gap1'] for q in p]
    print(k,'soft-mode crossing',cross(p,o),' exact channel-gap crossing',cross(p,g),' vs lowest triplet',cross(p,g1))
