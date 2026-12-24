from lsw import *; ex=full(); H=int(sys.argv[1]); L=int(sys.argv[2])
for R,r in eval(sys.argv[3]):
    t=time.time(); e0,e,p=run(H,R,r,L,nk=32,it=25); print('H',H,'layers',L,'R',R,'rows',r,'e %.6f loss per seam %.4f per site %.5f'%(e,(e-ex)*H,e-ex),f'{time.time()-t:.0f}s',flush=True)
