from fractions import Fraction as F
import json,sys
a,b=(json.load(open(x))for x in sys.argv[1:3]);assert len(a)==len(b)==336
out=[]
for x,y in zip(a,b):
 assert(x['L'],x['J'],x['T'],x['Q'],x['old'])==(y['L'],y['J'],y['T'],y['Q'],y['old'])
 p,q,r=F(x['old']),F(x['new']),F(y['new']);assert r<=q<=p
 out.append(dict(L=x['L'],J=x['J'],T=x['T'],Q=x['Q'],old=str(p),energy=str(q),hull=str(r),gain=str(p-r),hull_gain=str(q-r),strict=r<p,material=p-r>=F(1,1000),hull_material=q-r>=F(1,1000),rescued=y['rescued']))
print('all336 exact comparisons PASS',sum(z['strict']for z in out),sum(z['material']for z in out),sum(z['rescued']for z in out),sum(F(z['hull_gain'])>0 for z in out),sum(z['hull_material']for z in out))
print('ROWS',json.dumps(out,separators=(',',':')))
