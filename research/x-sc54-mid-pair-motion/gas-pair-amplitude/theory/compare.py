"""Share of the correlation energy that published states miss, against the ring model. Needs the record table: see "Run it" in ../../record-book/README.md."""
import sys,json,csv,re,os,pathlib
here=pathlib.Path(__file__).resolve().parent; book=here.parent.parent/'record-book'; sys.path[:0]=[str(here),str(book)]; os.chdir(book)
import method_shares as ms
from ring import cell,shares
from heg import lowest,hf
T={r['instance_id']:float(r['target']) for r in csv.DictReader(open('targets.csv')) if r['target']}

d=json.load(open('data/qmbl.json')); cache={}
out=[]
for i in d['instances']:
    m=re.match(r'(HEG[23]D)/(sc|square)_(\d+)_P_(\d+)_(\d+)_([\d.]+)$',i['instance_id'])
    if not m or i['instance_id'] not in T: continue
    dim=int(m[1][3]); N,a,b,rs=int(m[3]),int(m[4]),int(m[5]),float(m[6])
    if b not in (0,a) or N>70 or rs>50: continue
    t,x=(lowest(m[2],N,a,b) if dim==3 else hf(2,m[2],N,a,b)[:2]); C=t/rs**2+x/rs
    X=T[i['instance_id']]
    for r in i['rows']:
        if r['method']!='VMC' or r['ansatz'] not in ('SJ','SJB'): continue
        E=r['energy']/N; s=(r['sigma'] or 0)/N
        out.append((dim,N,int(b==0),rs,r['ansatz'],(r.get('method_detail') or '')[:46],100*(E-X)/(C-X),100*s/(C-X),i['instance_id']))
out.sort()
for o in out:
    k=o[:4]
    if k not in cache: cache[k]=shares(cell(o[1],o[3],o[0],o[2],qmax=9 if o[0]==3 else 14)[0])
    c=cache[k]
    print('%dD N%3d z%d rs %5.1f %-4s missing %5.2f(%.2f)  ring %5.2f  %s'%(o[0],o[1],o[2],o[3],o[4],o[6],o[7],c['J'] if o[4]=='SJ' else c['JB'],o[5]))
