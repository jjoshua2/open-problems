from exact import *
import hashlib
x=json.load(open('rows.json'));weight=0
for c in product([0,1],repeat=2):
 R0,s0,ix0,sg0=reps((0,*c));R1,s1,ix1,sg1=reps((1,*c));i=np.where(ix1[R0]>=0)[0];weight+=int(np.sum(abs(Z[R0[i]])))
assert weight==2048
z,w,ez,ew=poly(x['partition_trace'],x['cross_trace'])
ew=[F(3*k+1,2*S)*F(k*Wmax,B)*F(weight,d)/factorial(k)if k else F(0)for k in range(M+1)]
p=z,w,ez,ew
out={'root_trace_absolute_numerator':weight,'root_trace_denominator':d,'points':[],'covers':[]}
for t in map(F,['1.7','1.75','1.76','1.765','1.77','1.78','1.79','1.8','1.85','1.9',2,'2.5',3,4]):
 y=B/t;ee=F(3)**ceil(y);rz=ee*y**(M+1)/factorial(M+1);rq=Wmax/t*ee*y**M/factorial(M)
 Z0,Q=ev(z,y),ev(w,y);a=ev(ez,y)+rz;b=ev(ew,y)+rq;assert Z0>a
 vals=[i/j for i in(Q-b,Q+b)for j in(Z0-a,Z0+a)]
 lo,hi=min(vals),max(vals);out['points'].append({'T':str(t),'q':[str(lo),str(hi)],'Rz':str(rz),'Rq':str(rq)})
 print('point',t,float(lo),float(hi),flush=True)
for t,c in [('1.77','.999'),('1.78','.994'),('1.79','.990'),('1.8','.983'),('1.85','.960'),('1.9','.933'),(2,'.883'),('2.5','.666'),(3,'.504'),(4,'.300')]:
 t,c=F(t),F(c);b=cover(p,t,c);assert b
 out['covers'].append({'Tmin':str(t),'qU':str(c),'min_bernstein':b[0]});print('cover PASS',t,c,flush=True)
json.dump(out,open('tight.json','w'),sort_keys=True)
# Fresh actual source bytes and source identity inherited from prior exact finite T transfer.
for r in json.load(open('sources.json')):
 raw=r['data'].encode();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==r['pin']==r['current']
 print('source',r['path'],r['pin'],'PASS')
