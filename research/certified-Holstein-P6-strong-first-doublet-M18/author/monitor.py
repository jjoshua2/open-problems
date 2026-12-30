import subprocess,resource,time,os,pathlib,sys,json
resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2))
os.sched_setaffinity(0,{4,5})
avail=lambda:int(next(x.split()[1] for x in open('/proc/meminfo') if x.startswith('MemAvailable:')))
t=time.monotonic();a=avail();assert a>2560*1024
phase=sys.argv[1]
with open(phase+'.log','w') as f,open(phase+'.stderr','w') as er:
 p=subprocess.Popen(sys.argv[2:],stdout=f,stderr=er,start_new_session=True)
 reason=None
 while p.poll() is None:
  a=min(a,avail())
  if a<1024*1024:reason='aggregate guard'
  elif time.monotonic()-t>900:reason='wall guard'
  if reason:os.killpg(p.pid,9);p.wait();break
  time.sleep(.2)
receipt=dict(wall=time.monotonic()-t,peakKiB=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,minAvailableKiB=a,exit=p.returncode,reason=reason)
pathlib.Path(phase+'.resources.json').write_text(json.dumps(receipt,indent=2)+'\n')
assert p.returncode==0
