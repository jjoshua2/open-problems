"""Kinetic screening only on regular nearest-neighbor grids named plainly in the index."""
import csv
import math
import re
import sys
from pathlib import Path
def scan(s):
    match=re.fullmatch(r'Hubbard/(rectangular-([0-9]+)x([0-9]+)|square)_([0-9]+)_(P|O|PO|PA)_([0-9]+)_([0-9]+)(?:_t12_(-?[0-9.]+))?',s)
    if not match: return None
    kind,x,y,n,bc,num,u,tp=match.groups()
    n=int(n); x=int(x or math.isqrt(n));y=int(y or x);num=int(num);tp=float(tp or 0.)
    if x*y!=n:return None
    if len(bc)==1: bc=bc*2
    def cs(L,b):
        if b=='O': return [math.cos(math.pi*j/(L+1)) for j in range(1,L+1)]
        return [math.cos(2*math.pi*(j+(.5 if b=='A' else 0))/L) for j in range(L)]
    e=sorted(-2*(a+b)-4*tp*a*b for a in cs(x,bc[0]) for b in cs(y,bc[1]))
    ef=e[num-1]
    size=sum(abs(y-ef)<1e-9 for y in e)
    r=num-sum(y<ef-1e-9 for y in e)
    return dict(instance_id=s,Lx=x,Ly=y,bc=bc,n=num,U=u,tp=tp,gap=round(e[num]-ef,12),shell=size,
                occupied_in_shell=r,open_shell=int(r<size),products=math.comb(size,r)**2)
if __name__=='__main__':
    p=Path('hubbard_ids.txt')
    if len(sys.argv)>1:
        ids=[r['instance_id'] for r in csv.DictReader(open(sys.argv[1])) if r['instance_id'].startswith('Hubbard/')]
        p.write_text('\n'.join(ids)+'\n')
    ids=p.read_text().splitlines()
    rows=[entry for s in ids if (entry:=scan(s))]
    with open('screen.csv','w') as f:
        wr=csv.DictWriter(f,fieldnames=rows[0].keys());wr.writeheader();wr.writerows(rows)
    print(len(ids),len(rows),sum(s['open_shell'] for s in rows))
    print('Skipped', [s for s in ids if not scan(s)])
