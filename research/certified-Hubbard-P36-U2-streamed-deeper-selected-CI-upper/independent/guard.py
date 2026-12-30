import os,subprocess,resource,time
cpu=min(os.sched_getaffinity(0))
def pre():
 os.sched_setaffinity(0,{cpu})
 resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2))
start=time.monotonic()
p=subprocess.Popen(["./peer"],preexec_fn=pre,stdout=open("peer.log","w"),stderr=open("stderr.log","w"))
minavail=10**10;maxdisk=0
while p.poll() is None:
 with open('/proc/meminfo') as f:
  avail=next(int(x.split()[1]) for x in f if x.startswith('MemAvailable:'))
 minavail=min(minavail,avail)
 disk=sum(os.stat(x).st_size for x in os.listdir('.') if x.startswith('spill-') and os.path.exists(x))
 maxdisk=max(maxdisk,disk)
 if avail<1024**2 or disk>4*1024**3 or time.monotonic()-start>1190:
  p.terminate();p.wait();raise RuntimeError("resource guard")
 time.sleep(.2)
r=resource.getrusage(resource.RUSAGE_CHILDREN)
open("resource.log","w").write(f"exit={p.returncode} wall={time.monotonic()-start:.6f} user={r.ru_utime} system={r.ru_stime} maxrss_KiB={r.ru_maxrss} CPU={cpu} min_avail_KiB={minavail} peak_disk_bytes={maxdisk}\n")
assert p.returncode==0
