import subprocess,resource,time,os
resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
os.sched_setaffinity(0,{0})
avail=lambda:int(next(x.split()[1] for x in open('/proc/meminfo') if x.startswith('MemAvailable:')))
t=time.monotonic(); a=avail(); assert a>512*1024
with open('audit.log','w') as f:
 p=subprocess.Popen(['./audit'],stdout=f)
 while p.poll() is None:
  a=min(a,avail())
  if a<512*1024 or time.monotonic()-t>600:
   p.kill();p.wait();raise RuntimeError('resource guard')
  time.sleep(.1)
print('wall',time.monotonic()-t,'peakKiB',resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,'minAvailableKiB',a,'exit',p.returncode,file=open('resources.log','w'))
assert p.returncode==0
