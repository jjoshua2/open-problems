import ast,json,gzip,hashlib
from pathlib import Path
P=Path('../qmbl_heg2d_cid_clean/n18_c64')
old=gzip.decompress((P/'det_basis.txt.gz').read_bytes());assert hashlib.sha256(old).hexdigest()=='60dab3f95bbb6defcdc3534a4331f96abbb5c88fd5a60be4132bc9fc0c21460c'
oldrows=[tuple(map(int,l.split()))for l in old.decode().splitlines()]
hf=set(range(9))|set(range(197,206))
W=[]
for tag,r in [('05','0.5'),('01','0.1')]:
 t=ast.parse(Path('verify'+tag+'.py').read_text())
 v=next(x for x in t.body if isinstance(x,ast.Assign) and any(isinstance(y,ast.Name) and y.id=='W' for y in x.targets)).value
 w=json.loads(ast.literal_eval(v.args[0]));W.append(w)
 assert len(w['rank'])==len(w['b'])==256
 assert not set(map(tuple,w['rank']))&set(oldrows) and len(set(map(tuple,w['rank'])))==256
 from collections import Counter
 assert Counter(len(hf-set(x))for x in w['rank'])=={3:64,4:192}
 c=gzip.decompress((P/f'coefficients{r}.txt.gz').read_bytes())
 assert hashlib.sha256(c).hexdigest()=={'05':'c3987858848f48ba43d29cc8d2d62538130184433cc8745c160de98d3d7184ac','01':'bcf25cffab313851f7698114830e3e25d5f0dad9760d33f146c4efd72af325bd'}[tag]
 Path(f'combined_basis{tag}.txt').write_text(old.decode().rstrip()+'\n'+'\n'.join(' '.join(map(str,x))for x in w['rank'])+'\n')
 Path(f'combined_coef{tag}.txt').write_text(c.decode().rstrip()+'\n'+'\n'.join(map(str,w['b']))+'\n')
 print(tag,'old',hashlib.sha256(c).hexdigest(),'new support',len(w['rank']),'64 triple/192 quad')
assert W[0]['rank']==W[1]['rank']
