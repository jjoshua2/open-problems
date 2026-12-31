import cone, cone2; from imps import *; torch.set_num_threads(2)
S=pickle.load(open('H4a_s.pkl','rb')); D=Dense(S); x,R,r=pickle.load(open('H4a_x.pkl','rb')); cp=Coupling(R,r,x[:len(Coupling(R,r).keys)])
for e in 'tb':
    a,b=cone.Cone(D,e,cp),cone2.Cone(D,e,cp)
    for n,lower,ins,extra in ((2,True,None,None),(4,True,None,None),(4,False,None,None),(4,True,{(1,1):(RE['J'],True)},None),(4,False,{(1,1):(RE['X'],False)},None),(4,True,None,{(1,1):1}),(2,False,{(0,1):(RE['J'],True)},None)):
        t=time.time(); u=a.dens(n,lower,ins,extra); t1=time.time(); v=b.dens(n,lower,ins,extra); print(e,n,lower,ins and list(ins),extra,'difference %.1e'%float((u-v).abs().max()),f'{t1-t:.2f}s {time.time()-t1:.2f}s')
u=b.dens(4,True); v=b.dens(4,False); p=pats(4); sg=torch.tensor([s_(k,0) for k in range(4)]); ix=(((p*sg)+1)*3**torch.arange(3,-1,-1)).sum(1).long(); print('lower from upper',float((u-v[ix]).abs().max()))
