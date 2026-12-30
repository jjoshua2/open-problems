from fractions import Fraction as F
from pathlib import Path
import json,hashlib,collections
p=Path('/tmp/ap16_seven_direct_lift')
a=json.load(open(p/'preflight.json'));c=json.load(open(p/'certificate.json'));z=Path('audit.log').read_text().splitlines()
r=z[0].split();assert list(map(int,r[1:9]))==[a[k]for k in ['P','Qc','S','T','EPP','EPQ','internalDirected','externalDirected']] and r[10]==a['graphSHA']
for typ in ['S','T']:
 r=next(l.split() for l in z if l.startswith(typ+' rows '))
 assert int(r[2])==c[typ+'_count'] and int(r[4])==c[typ+'_bad']
 assert int(r[6])==int(r[4])==int(r[8])==int(r[10])==int(r[12])
 m=next(l.split()for l in z if l.startswith('min '+typ+' 0 '))
 assert [int(m[i])for i in [3,4,5]]==[int(c[typ+'_min_num']),int(c[typ+'_min_den']),c[typ+'_min_key']]
 l=next(l.split()for l in z if l.startswith('min '+typ+' 1 '));u=next(l.split()for l in z if l.startswith('min '+typ+' 2 '))
 print(typ,'tight minima intervals:',F(int(l[3]),int(l[4])),F(int(u[3]),int(u[4])),'normalized by 1e9:',float(F(int(l[3]),int(l[4])*10**9)),float(F(int(u[3]),int(u[4])*10**9)))
rows=[]
for line in Path('fail-T.tsv').read_text().splitlines()[1:]:
 key,n10,d10,n12,u12,d12=map(int,line.split())
 assert F(n10,d10)<=F(n12,d12)<=F(u12,d12)<0
 rows.append((key,F(n12,d12),F(u12,d12)))
assert len(rows)==6563 and len({r[0]for r in rows})==6563 and all(rows[i][0]<rows[i+1][0] for i in range(len(rows)-1))
assert len(Path('fail-S.tsv').read_text().splitlines())==1
worst=min(rows,key=lambda r:r[1]);assert worst[0]==c['T_min_key'] and worst[1]==worst[2]==F(int(c['T_min_num']),int(c['T_min_den']))
def coord(k):return k>>49,[(k>>(7*j))&127 for j in range(7)]
rank=collections.Counter(sum(coord(k)[1]) for k,_,_ in rows);mask=collections.Counter(coord(k)[0] for k,_,_ in rows)
print('all 6563 failures same original/tight lower and all true negative at tight upper; rank count',dict(sorted(rank.items())))
print('worst key and coords',worst[0],coord(worst[0]),'exact margin before /1e9',worst[1],'normalized',float(worst[1]/10**9))
assert hashlib.sha256((p/'witness.tsv').read_bytes()).hexdigest()=='16a75c6dcfcc3be261f1ce80f46033f43ece1838defcd2a729df091c642bc8c9'
assert Path('input.txt').read_bytes()==(p/'n3-input.txt').read_bytes()
print('full infinite lift NONWIN, finite S principal lower PASS; no target falsification')
