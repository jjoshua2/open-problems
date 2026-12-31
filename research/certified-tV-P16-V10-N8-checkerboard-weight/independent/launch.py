import os,subprocess,time,resource,json,shutil
def avail():return int(next(x.split()[1] for x in open('/proc/meminfo') if x.startswith('MemAvailable:')))
assert avail()>1536*1024 and shutil.disk_usage(".").free>=512*1024**2
def setup():
 os.sched_setaffinity(0,{2,3})
 resource.setrlimit(resource.RLIMIT_AS,(512*1024**2,512*1024**2))
t=time.monotonic();p=subprocess.Popen(['python','verify.py'],preexec_fn=setup,stdout=open('audit.log','w'),stderr=open('stderr.log','w'))
low=avail();reason=None
while p.poll() is None:
 low=min(low,avail())
 if low<1024**2 or shutil.disk_usage(".").free<512*1024**2 or time.monotonic()-t>110:reason='guard';p.terminate();break
 time.sleep(.1)
rc=p.wait();r=resource.getrusage(resource.RUSAGE_CHILDREN)
out=dict(elapsed=time.monotonic()-t,peak_rss_KiB=r.ru_maxrss,min_host_KiB=low,exit=rc,stop_reason=reason)
open('resources.json','w').write(json.dumps(out,indent=2)+'\n');print(out);assert rc==0 and not reason
