import subprocess,time,resource,json,sys
start=time.monotonic();out=[]
for name,cmd in [('compile',['g++','-std=c++17','-O2','-Wall','-Wextra','-Werror','geom.cpp','-o','geom']),('native',['./geom']),('independent',[sys.executable,'-I','-B','independent.py'])]:
 t=time.monotonic();r=subprocess.run(['timeout','60','taskset','-c','2','prlimit','--as=134217728','--fsize=2097152','--',*cmd],capture_output=True,text=True,timeout=max(1,120-(t-start)));usage=resource.getrusage(resource.RUSAGE_CHILDREN); rec={'name':name,'returncode':r.returncode,'seconds':time.monotonic()-t,'children_hwm_kib':usage.ru_maxrss,'stdout':r.stdout,'stderr':r.stderr};out.append(rec); print(json.dumps(rec),flush=True)
 if r.returncode or usage.ru_maxrss>65536 or time.monotonic()-start>120: sys.exit(1)
assert json.loads(out[1]['stdout'])==json.loads(out[2]['stdout'])
print(json.dumps({'verdict':'PASS','elapsed':time.monotonic()-start,'matched':json.loads(out[1]['stdout'])}),flush=True)
