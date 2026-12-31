import pickle, sys; from hh import *
psi=pickle.load(open(sys.argv[1],'rb')); L=int(sys.argv[2]); md=model(psi.L//2,*map(float,sys.argv[3:6]),psi.sites[1].dim-1,"infinite")
psi.canonical_form(); print(repr(float(md.H_MPO.expectation_value(psi))*2*L))
