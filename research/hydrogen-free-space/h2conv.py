import sys, time
from heis import h2
for b in sys.argv[1].split(","):
    for R in (1.6,2.0,2.4,2.8,3.2,3.6):
        t=time.time(); a=h2(R,b); print(b,R,"S %.7f T %.7f V %.7f J %.7f %.0fs"%(a[0],a[1],(a[0]+3*a[1])/4+1,a[1]-a[0],time.time()-t),flush=True)
