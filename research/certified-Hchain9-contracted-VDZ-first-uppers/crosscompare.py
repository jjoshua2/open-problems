from pathlib import Path
from fractions import Fraction as F
import json,hashlib,csv
a=Path('/tmp/Hchain9-contracted-VDZ-LaneA-actual-20270102');b=Path('/tmp/Hchain9-contracted-VDZ-LaneB-actual-20270102')
h=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def overlap(x,y):
 x,y=list(map(F,x)),list(map(F,y))
 assert len(x)==len(y)==2 and x[0]<=x[1] and y[0]<=y[1] and max(x[0],y[0])<=min(x[1],y[1])
 return max(x[0],y[0]),min(x[1],y[1])
rr=[]
for i in range(9):
 p=a/f'ROW-{i}.json';q=b/f'ROW-{i}.json';x=json.loads(p.read_bytes());y=json.loads(q.read_bytes())
 assert {k:v for k,v in x.items() if k!='proof'}=={k:v for k,v in y.items() if k!='proof'}
 assert x['status']=='PASS' and x['negative'] and x['lower_sanity'] and x['material']
 px,py=x['proof'],y['proof']
 keys=['U_total_interval','U_physical_interval','pi','C','K0','A0','J0','eta','z']
 for k in keys: overlap(px[k],py[k])
 overlap(px['a'],py['projector_a']);overlap(px['b'],py['projector_b'])
 N=x['N'];U=max(F(x['upper_physical']),F(y['upper_physical']));assert F(x['upper_physical'])>=F(px['U_physical_interval'][1]) and F(y['upper_physical'])>=F(py['U_physical_interval'][1])
 assert F(x['upper_physical'])*N==F(x['upper_total']) and F(y['upper_physical'])*N==F(y['upper_total'])
 assert F(x['active_lower'])<=U<0 and F(x['raw_lower'])==F(x['active_lower'])*N
 li,hi=overlap(px['U_physical_interval'],py['U_physical_interval'])
 rr.append(dict(id=x['id'],N=N,R=x['R'],upper_physical=str(U),upper_total=str(U*N),active_lower=x['active_lower'],raw_lower=x['raw_lower'],A_row_sha=h(p),B_row_sha=h(q),overlap_width=str(hi-li)))
 print(x['id'],float(U),float(F(x['active_lower'])), 'gap',float(U-F(x['active_lower'])))
z=dict(status='PASS',count=len(rr),same_upper_ticks_all=True,matched_common_intervals_per_row=11,A_final=h(a/'TARGET-FINAL.sha256'),B_final=h(b/'TARGET-FINAL.sha256'),rows=rr)
Path('/tmp/Hchain9-VDZ-crosscompare.json').write_text(json.dumps(z,sort_keys=True,separators=(',',':'))+'\n')
with open('/tmp/Hchain9-VDZ-uppers.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr)
