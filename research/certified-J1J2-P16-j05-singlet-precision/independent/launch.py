import os,subprocess,time,resource,json,shutil
def av():return int(next(x.split()[1]for x in open('/proc/meminfo')if x.startswith('MemAvailable:')))
assert av()>2560*1024 and shutil.disk_usage('.').free>=512*1024**2
t=time.monotonic();env=dict(os.environ,DEADLINE_MS=str(int((time.time()+900)*1000)))
def setup():os.sched_setaffinity(0,{2,3})
p=subprocess.Popen(['node','--max-old-space-size=768','replay.js'],preexec_fn=setup,env=env,stdout=open('replay.log','w'),stderr=open('stderr.log','w'))
low=av();peak=0;reason=None
while p.poll() is None:
 low=min(low,av())
 try:
  rss=int(next(x.split()[1]for x in open(f'/proc/{p.pid}/status')if x.startswith('VmRSS:')));peak=max(peak,rss)
 except (OSError,StopIteration):pass
 if low<1024**2 or peak>1536*1024 or time.monotonic()-t>895 or shutil.disk_usage('.').free<512*1024**2:reason='guard';p.terminate();break
 time.sleep(.05)
rc=p.wait();out=dict(elapsed=time.monotonic()-t,monitoredPeakKiB=peak,childPeakKiB=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,minHostKiB=low,exit=rc,stop=reason)
open('resources.json','w').write(json.dumps(out,indent=2)+'\n');print(out);assert rc==0 and not reason
