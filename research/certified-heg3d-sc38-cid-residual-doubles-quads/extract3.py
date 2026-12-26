import ast,json,gzip,hashlib
from pathlib import Path
from collections import Counter
P=Path('../qmbl_sc_cid38_54_clean/n38_c14_12k')
old=gzip.decompress((P/'det_basis.txt.gz').read_bytes());assert hashlib.sha256(old).hexdigest()=='bf7a8ebc675c44ee4ba6150ba7428b914e61808727e5db7ffd3908b998a90fc9'
oldrows=[tuple(map(int,l.split()))for l in old.decode().splitlines()];hf=set(range(19))|set(range(251,270));W={}
for tag,r in [('1','1'),('05','05'),('double1','1'),('quad1','1')]:
 t=ast.parse(Path('verify'+('_' if tag in ('double1','quad1') else '')+tag+'.py').read_text())
 v=next(x for x in t.body if isinstance(x,ast.Assign) and any(isinstance(y,ast.Name) and y.id=='W' for y in x.targets)).value
 w=json.loads(ast.literal_eval(v.args[0]));W[tag]=w
 assert len(w['rank'])==len(w['b']) and not set(map(tuple,w['rank']))&set(oldrows) and len(set(map(tuple,w['rank'])))==len(w['rank'])
 print(tag,Counter(len(hf-set(x))for x in w['rank']))
 c=gzip.decompress((P/f'coefficients{r}.txt.gz').read_bytes());assert hashlib.sha256(c).hexdigest()=={'1':'270de72a77fdc4c58a31b90a640c9aaecf36bb2eb1fdb084b27e3f0ba069def6','05':'09cf48eda2aee10b3952cb9d4bb5a2551af46dad376e3fe5bafa3d749dd89798'}[r]; print('old coef sha',hashlib.sha256(c).hexdigest())
 Path(f'combined_basis{tag}.txt').write_text(old.decode().rstrip()+'\n'+'\n'.join(' '.join(map(str,x))for x in w['rank'])+'\n');Path(f'combined_coef{tag}.txt').write_text(c.decode().rstrip()+'\n'+'\n'.join(map(str,w['b']))+'\n')
assert W['1']['rank']==W['05']['rank']
assert set(map(tuple,W['1']['rank']))==set(map(tuple,W['double1']['rank']))|set(map(tuple,W['quad1']['rank']))
assert len(W['1']['rank'])==256 and len(W['double1']['rank'])==len(W['quad1']['rank'])==128
assert Counter(len(hf-set(x))for x in W['1']['rank'])=={2:128,4:128}
