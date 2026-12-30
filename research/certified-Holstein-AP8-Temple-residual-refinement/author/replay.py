import os, subprocess, resource, time, json
allowed=sorted(os.sched_getaffinity(0))
os.sched_setaffinity(0,set(allowed[:2]))
t=time.monotonic()
with open('moments.log','w') as f:
    subprocess.run(['node','--max-old-space-size=2400','moments.js'],stdout=f,check=True,timeout=1200)
with open('optimization.log','w') as f:
    subprocess.run(['python3','optimize.py'],stdout=f,check=True,timeout=max(1,1200-(time.monotonic()-t)))
r=resource.getrusage(resource.RUSAGE_CHILDREN)
receipt={'wallSeconds':time.monotonic()-t,'maxRssKiB':r.ru_maxrss,'cpus':allowed[:2],'cpuUserSeconds':r.ru_utime,'cpuSystemSeconds':r.ru_stime}
assert r.ru_maxrss<3*1024*1024
open('resources.json','w').write(json.dumps(receipt,indent=2)+'\n')
