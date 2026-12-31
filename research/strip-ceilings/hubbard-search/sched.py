"""sched.py run.py "PLAN" [cut]: energy, time, memory of a schedule"""
import sys,types,resource,gc
s=open(sys.argv[1]).read(); m=types.ModuleType('m'); m.__file__='x'; exec(compile(s,'run','exec'),m.__dict__); plan=eval(sys.argv[2]); mem=lambda: '%.2f GB'%(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6)
th,st,A,C=m.unpack(); h=m.Half(m.strip_hamiltonian(st,float(sys.argv[3]) if len(sys.argv)>3 else .03),28); h.start(A,C); h.middle(12); t=m.time.time()
for D,p,k in plan: e,x=h.cycle(D,p,k); print((D,p,k),h.show() if 0 else '',h.size(16),'effective %.6f'%x,'lost %.1e'%h.maxlost,'%.1fs'%(m.time.time()-t),mem(),flush=True)
A,C=h.A,h.C; del h; gc.collect(); P=m.Proof(A,C,28,lambda *a:None); r=P.rows(); t1=m.time.time(); G=[m.gate(x) for x in th]; e=m.seam_energy(G,P); print('E %.6f'%((r[0]+e[0])/32),'error %.1e'%((r[1]+e[1])/32),'%.1fs'%(m.time.time()-t),mem(),flush=True)
