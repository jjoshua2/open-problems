from fractions import Fraction as F
import json,sys
old,new=(json.load(open(x))for x in sys.argv[1:3]);assert len(old)==len(new)==70
rows=[]
for a,b in zip(old,new):
 assert (a['L'],a['Q'],a['T'],a['simple'])==(b['L'],b['Q'],b['T'],b['simple'])
 x,y=F(a['orbit']),F(b['orbit']);assert y<=x
 rows.append(dict(L=a['L'],Q=a['Q'],T=a['T'],old=str(x),new=str(y),gain=str(x-y),strict=y<x,material=x-y>=F(1,1000),rescued=b['strict'] and not a['strict']))
assert sum(z['strict']for z in rows)==sum(z['material']for z in rows)==16 and sum(z['rescued']for z in rows)==11
print("exact 70 compared,16 material gains,11 rescues")
print(json.dumps(rows,separators=(',',':')))
