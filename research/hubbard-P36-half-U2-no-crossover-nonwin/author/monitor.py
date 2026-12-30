"""Resource guard for our own process group; never touch other lane."""
import os,time,sys,subprocess,signal,json,resource,re
start=time.monotonic();deadline=start+1800
avail=lambda:int(next(l.split()[1] for l in open('/proc/meminfo') if l.startswith('MemAvailable:')))
assert avail()>2560*1024+512*1024, 'aggregate RAM headroom inadequate before run'
env=os.environ.copy()
env.update({'OPENBLAS_NUM_THREADS':'2','OMP_NUM_THREADS':'2','MKL_NUM_THREADS':'2','DEADLINE_MONOTONIC':str(deadline)})
def pg_RSS(pgid):
 total=0
 for p in os.listdir('/proc'):
  if not p.isdigit():continue
  try:
   if os.getpgid(int(p))!=pgid:continue
   for l in open('/proc/'+p+'/status'):
    if l.startswith('VmRSS:'):total+=int(l.split()[1]);break
  except (FileNotFoundError,ProcessLookupError,PermissionError):pass
 return total
with open('outer.log','w') as log:
 p=subprocess.Popen(['taskset','-c','5,6','bash','run.sh'],env=env,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
 peak=0;low=avail();reason=None
 while p.poll() is None:
  rss=pg_RSS(p.pid);a=avail();peak=max(peak,rss);low=min(low,a)
  if rss>2560*1024:reason='own process group RSS cap'
  if a<512*1024:reason='aggregate host headroom guard'
  if time.monotonic()>deadline:reason='wall clock cap'
  if os.path.exists('lp.log'):
   with open('lp.log','r',errors='replace') as f:
    raw=f.read()
   # Ignore options JSON and successful off diagnostics; prohibit only actual fallback announcements.
   if re.search(r'clean up with simplex|Using EKK|dual[- ]simplex|primal[- ]simplex|Starting crossover|Running crossover as requested|FORBIDDEN_FALLBACK_INTERRUPT',raw,re.I):
    reason='forbidden solver fallback announcement'
  if reason:
   try:os.killpg(p.pid,signal.SIGTERM)
   except ProcessLookupError:pass
   try:p.wait(3)
   except subprocess.TimeoutExpired:
    try:os.killpg(p.pid,signal.SIGKILL)
    except ProcessLookupError:pass
   break
  time.sleep(.25)
 rc=p.wait()
 out=dict(elapsed=time.monotonic()-start,peak_group_rss_kib=peak,min_host_available_kib=low,stop_reason=reason,exit=rc)
 print(json.dumps(out,indent=2))
 json.dump(out,open('monitor-receipt.json','w'),indent=2)
 if reason or rc:sys.exit(1)
