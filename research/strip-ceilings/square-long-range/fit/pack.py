"""pack.py state.pkl fit.pkl R r out.pkl : state with the couplings and gates of a fit"""
import sys; from update import *
a=sys.argv; d=pickle.load(open(a[2],'rb')); M=type('M',(),{})(); import e2,torch; M.e2=e2; M.t=torch; M.th=Th(int(a[3]),int(a[4])); S,_,_,lay=pickle.load(open(a[1],'rb')); save(a[5],S,M,[d[0].get(k,0.) for k in M.th.keys],d[1],lay)
