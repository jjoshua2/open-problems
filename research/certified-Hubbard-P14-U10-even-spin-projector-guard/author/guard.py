import os,subprocess,time,signal,json
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
avail=lambda:int(next(x for x in open('/proc/meminfo') if x.startswith('MemAvailable:')).split()[1])
assert avail()>=1048576
t=time.monotonic();os.environ['DEADLINE_MONOTONIC']=str(t+900)
p=subprocess.Popen(['taskset','-c','4,5','bash','run.sh'],start_new_session=True)
peak=0;low=avail();reason='exit';diskmax=0
while p.poll() is None:
 rss=0
 for x in os.listdir('/proc'):
  if not x.isdigit():continue
  try:
   if os.getpgid(int(x))==p.pid:rss+=int(next(l for l in open(f'/proc/{x}/status') if l.startswith('VmRSS:')).split()[1])
  except (FileNotFoundError,StopIteration,ProcessLookupError,PermissionError):pass
 a=avail();peak=max(peak,rss);low=min(low,a)
 disk=sum(os.path.getsize(os.path.join(r,f)) for r,_,fs in os.walk('.') for f in fs if os.path.isfile(os.path.join(r,f)));diskmax=max(diskmax,disk)
 if rss>1572864 or a<1048576 or time.monotonic()-t>900 or disk>1024**3:reason='guard';os.killpg(p.pid,signal.SIGKILL);break
 time.sleep(.2)
p.wait();open('resources.json','w').write(json.dumps(dict(peak_kib=peak,min_avail_kib=low,elapsed=time.monotonic()-t,exit=p.returncode,reason=reason,diskmax=diskmax))+'\n')
raise SystemExit(p.returncode)
