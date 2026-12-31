import sys; from hh import *
U,w,g,M=float(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4])
md=model(2,U,w,g,M,"infinite")
psi=MPS.from_product_state(md.lat.mps_sites(),["full","2","empty","0"],bc="infinite")
for chi in map(int,sys.argv[5].split(',')):
    t=time.time()
    eng=dmrg.TwoSiteDMRGEngine(psi,md,{"mixer":True,"mixer_params":{"amplitude":1e-3,"decay":2,"disable_after":10},"trunc_params":{"chi_max":chi,"svd_min":1e-9},"max_E_err":1e-9,"max_sweeps":120,"min_sweeps":20})
    E,psi=eng.run()
    print(chi,"E/site",E*2 ,"x504",E*2*504,"S",psi.entanglement_entropy(),"trunc",max(eng.sweep_stats["max_trunc_err"][-1:]),"n",psi.expectation_value("Ntot",[0,2]),"m",psi.expectation_value("N",[1,3]),"top",abs(psi.get_theta(1,1).to_ndarray()[0,-1,:]).max(),f"{time.time()-t:.0f}s",flush=True)
    import pickle; pickle.dump(psi,open(f"inf_U{U}_g{g}_M{M}_chi{chi}.pkl","wb"))
