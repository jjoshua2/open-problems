"""Coarse exploratory controls only; not used for claimed interval."""
import mix_run as m
from fractions import Fraction as F
from itertools import product
import json,sys,time
q=[(.002,3),(.012,12),(.1,45)]; z=[(.004,4),(.02,10)]
if len(sys.argv)>1 and sys.argv[1]=='allocation':
 for a,b,c in [(1,1,1)]+[(x,x,1) for x in (.99,.975,.95,.9,.85)]+[(x,1,c) for x,c in product((.99,.975,.95),(.5,1,2))]+[(1,x,c) for x,c in product((.99,.975,.95),(.5,1,2))]:
  m.ALLOC=(a,b,c)
  try:lo=m.lower(m.LOWER,q,z)
  except SystemExit as e:print(json.dumps({'allocation':[a,b,c],'error':str(e)}));continue
  print(json.dumps({'allocation':[a,b,c],'lower_screen':lo}),flush=True)
else:
 for mix in [[(F(1),F(1))],[(F(4,5),F(1,2)),(F(6,5),F(1,2))],[(F(9,10),F(1,2)),(F(11,10),F(1,2))],[(F(3,5),F(1,4)),(F(6,5),F(3,4))],[(F(7,10),F(1,8)),(F(1),F(7,8))],[(F(1),F(7,8)),(F(13,10),F(1,8))]]:
  m.MIX=mix
  for R in (1.32,1.42,1.52):
   t=time.time();par=(R,)+m.LOWER[1:];label={'mix':[(str(r),str(w)) for r,w in mix],'R':R}
   try:L=m.lower(par,q,z)
   except SystemExit as e:print(json.dumps({**label,'error':str(e)}),flush=True);continue
   print(json.dumps({**label,'lower_screen':L,'seconds':time.time()-t}),flush=True)
