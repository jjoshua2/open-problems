import os,subprocess,resource,time,json,signal
cpu=7
def avail():
 return int(next(l.split()[1] for l in open('/proc/meminfo') if l.startswith('MemAvailable:')))
assert avail()>1024**2+256*1024
def setup():
 os.sched_setaffinity(0,{cpu})
 resource.setrlimit(resource.RLIMIT_AS,(256*1024**2,256*1024**2))
start=time.monotonic()
p=subprocess.Popen(['bash','run.sh'],preexec_fn=setup,start_new_session=True,stdout=open('outer.log','w'),stderr=subprocess.STDOUT)
low=avail(); reason=None
while p.poll() is None:
 a=avail();low=min(low,a)
 if a<1024**2:reason='aggregate host headroom'
 if time.monotonic()-start>180:reason='wall cap'
 if reason:
  os.killpg(p.pid,signal.SIGTERM);break
 time.sleep(.05)
rc=p.wait();r=resource.getrusage(resource.RUSAGE_CHILDREN)
out=dict(cpu=cpu,elapsed=time.monotonic()-start,peak_rss_KiB=r.ru_maxrss,min_host_available_KiB=low,stop_reason=reason,exit=rc)
open('monitor-receipt.json','w').write(json.dumps(out,indent=2)+'\n')
print(json.dumps(out))
assert not reason and rc==0
