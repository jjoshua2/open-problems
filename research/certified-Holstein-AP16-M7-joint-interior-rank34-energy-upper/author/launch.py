import json,os,resource,signal,subprocess,time,pathlib
CAP=int(1.5*2**30); MIN=1*2**30
def avail():return int(next(l.split()[1] for l in open('/proc/meminfo') if l.startswith('MemAvailable:')))*1024
def caps():
    resource.setrlimit(resource.RLIMIT_AS,(CAP,CAP))
    os.sched_setaffinity(0,{2,3})
a0=avail(); assert a0>=CAP+MIN, ('initial aggregate',a0)
assert {2,3}<=os.sched_getaffinity(0)
os.environ.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1')
start=time.monotonic(); peak=0; mina=a0; stop=None; phases=[]
for cmd,log in [(['python3','prepare.py'],'prepare.log'),(['./interior'],'run.log'),(['python3','optimize.py'],'optimization.log')]:
    with open(log,'w') as f:
        p=subprocess.Popen(cmd,stdout=f,stderr=subprocess.STDOUT,preexec_fn=caps,start_new_session=True)
        ts=time.monotonic()
        while p.poll() is None:
            a=avail();mina=min(mina,a)
            try:
                s=pathlib.Path('/proc')/str(p.pid)/'status';rss=int(next(l.split()[1] for l in s.read_text().splitlines() if l.startswith('VmRSS:')))*1024;peak=max(peak,rss)
            except (FileNotFoundError,StopIteration):pass
            if a<MIN or peak>CAP or time.monotonic()-start>1170:
                stop='availability' if a<MIN else ('rss' if peak>CAP else 'wall');os.killpg(p.pid,signal.SIGTERM);break
            time.sleep(.3)
        rc=p.wait();phases.append(dict(command=cmd,exit=rc,wall=time.monotonic()-ts))
    if rc!=0 or stop:break
json.dump(dict(initialAvailable=a0,minAvailable=mina,monitoredPeakRSS=peak,childPeakRSSKiB=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,wallSeconds=time.monotonic()-start,cpus=[2,3],phases=phases,stop=stop),open('resources.json','w'),indent=2)
