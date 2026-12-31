import subprocess,sys,time,resource
t=time.time(); out,err=sys.argv[1:3]; r=subprocess.run(sys.argv[3:],stdout=open(out,'w'),stderr=open(err,'w')); u=resource.getrusage(resource.RUSAGE_CHILDREN); print('exit',r.returncode,'time %.0f s'%(time.time()-t),'cpu %.0f s'%(u.ru_utime+u.ru_stime),'memory %.2f GB'%(u.ru_maxrss/1e6),file=open(err,'a'))
