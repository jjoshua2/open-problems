import subprocess,time,os,signal
p=subprocess.Popen(['taskset','-c','4,5','python','-u','audit.py'],start_new_session=True)
t=time.monotonic();peak=0;reason='exit'
while p.poll() is None:
 try:
  with open(f'/proc/{p.pid}/status') as f:rss=int(next(x for x in f if x.startswith('VmRSS:')).split()[1])
  avail=int(next(x for x in open('/proc/meminfo') if x.startswith('MemAvailable:')).split()[1])
  peak=max(peak,rss)
  if rss>1572864 or avail<1048576 or time.monotonic()-t>900:
   reason=f'guard rss={rss} avail={avail} elapsed={time.monotonic()-t}';os.killpg(p.pid,signal.SIGKILL);break
 except (StopIteration,FileNotFoundError):pass
 time.sleep(.2)
p.wait()
open('resources.txt','w').write(f'exit={p.returncode} peak_kib={peak} elapsed={time.monotonic()-t} reason={reason}\n')
raise SystemExit(p.returncode)
