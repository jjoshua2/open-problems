import subprocess,resource,time,os,pathlib
resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2))
os.sched_setaffinity(0,{0})
avail=lambda:int(next(x.split()[1] for x in open('/proc/meminfo') if x.startswith('MemAvailable:')))
t=time.monotonic();a=avail();assert a>2560*1024
with open('audit.log','w') as f,open('stderr.log','w') as er:
 p=subprocess.Popen(['./audit'],stdout=f,stderr=er)
 reason=None
 while p.poll() is None:
  a=min(a,avail())
  if a<1024*1024:reason='aggregate guard'
  elif time.monotonic()-t>2400:reason='wall guard'
  elif sum(x.stat().st_size for x in pathlib.Path('.').glob('*') if x.is_file())>1024**3:reason='scratch guard'
  if reason:p.kill();p.wait();break
  time.sleep(.25)
print('wall',time.monotonic()-t,'peakKiB',resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,'minAvailableKiB',a,'exit',p.returncode,'reason',reason,file=open('resources.log','w'))
assert p.returncode==0
