import sys; from kg import *; torch.set_num_threads(2); o=int(sys.argv[1]); S,F,th=pickle.load(open(sys.argv[2],'rb')); t=time.time(); L=Seam(4,o); print(L.inb,L.cross,L.inner,flush=True)
E=L.values(S.AL); print('values',time.time()-t,flush=True); O=L.dens(E); print('dens',time.time()-t,float(O['l1'].reshape(-1)@O['l1'])); print('identity %.6f'%((float(L.energy(O,torch.eye(1024,dtype=T64)))+L.pl)/L.n),time.time()-t,flush=True)
if o==0:   # check against the old network with bow tie gates only
    net=Net(L.lat,circuit('b',4)); net.compile(torch.float64); st=St(S.u1()); D=net.densities(st); g=net.gates(th[-2:]); print('old net: bow ties only %.6f'%net.total(st,D,g)); 
    from net import *
    G=torch.eye(1024,dtype=T64)
    for x,q in enumerate(circuit('b',4)[0]):
        ix=[L.sites.index(s) for s in q]; rest=[i for i in range(10) if i not in ix]; K=torch.kron(g[x].contiguous(),torch.eye(32,dtype=T64)).reshape([2]*20); od=ix+rest; inv=[od.index(i) for i in range(10)]; G=K.permute(*inv,*[10+i for i in inv]).reshape(1024,1024)@G
    print('new: bow ties only %.6f'%((float(L.energy(O,G))+L.pl)/L.n),flush=True)
R=fit(L,O,start(),float(sys.argv[3])); torch.save(R,f'g{o}.pt')
