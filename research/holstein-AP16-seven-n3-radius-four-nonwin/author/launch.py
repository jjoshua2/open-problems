import json,os,resource,signal,subprocess,time,pathlib
cap=int(3.5*2**30); avail_min=512*2**20
def avail():
    return int(next(l.split()[1] for l in open('/proc/meminfo') if l.startswith('MemAvailable:')))*1024
def setcaps():
    resource.setrlimit(resource.RLIMIT_AS,(cap,cap))
    os.sched_setaffinity(0,set(sorted(os.sched_getaffinity(0))[:2]))
a0=avail(); assert a0>=2400000000+avail_min
assert os.statvfs(".").f_bavail*os.statvfs(".").f_frsize>=256*2**20
start=time.monotonic(); peak=0; mina=a0; reason=None
with open('run.log','w') as f:
    p=subprocess.Popen(['./lift'],stdout=f,stderr=subprocess.STDOUT,preexec_fn=setcaps,start_new_session=True)
    while p.poll() is None:
        a=avail();mina=min(mina,a)
        try:
            status=pathlib.Path('/proc')/str(p.pid)/'status'
            rss=int(next(l.split()[1] for l in status.read_text().splitlines() if l.startswith('VmRSS:')))*1024
            peak=max(peak,rss)
        except (FileNotFoundError,StopIteration):pass
        if a<avail_min or peak>cap or time.monotonic()-start>1740:
            reason='availability' if a<avail_min else ('rss' if peak>cap else 'wall')
            os.killpg(p.pid,signal.SIGTERM);break
        time.sleep(.3)
    rc=p.wait()
p=pathlib.Path('resources.json')
p.write_text(json.dumps(dict(initialAvailable=a0,minAvailable=mina,monitoredPeakRSS=peak,childPeakRSSKiB=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,wallSeconds=time.monotonic()-start,exit=rc,stop=reason),indent=2))
