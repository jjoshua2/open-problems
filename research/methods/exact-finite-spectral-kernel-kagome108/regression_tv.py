from spectral_kernel import *
import json
a=json.load(open('prior_tv_rows.json'));rows=a['rows'];exact_G=0;looser_chi=0;root_improve=0;flags=[]
for r in rows:
 T=F(r['T']);fl,fu=map(F,r['F']);M=F(r['M3_U']);sl,su=map(F,r['S'])
 x=SpectralInput(T,fl,fu,M,sl,su);z=spectral(x)
 # Exact regression of common frequency bounds (prior j0 is its moment lower, not full static chi).
 assert z['G_L']==r['G_j_L'][1:] and z['G_U']==r['G_j_U'];exact_G+=1
 assert z['S']==r['S']
 # Input here is only rounded stored S endpoints, so recomputed χ can only be looser than
 # prior unrounded same S anchors. Quantify, do not register new endpoints.
 a1,b1=map(F,z['chi']);a0,b0=map(F,r['chi'])
 assert a1<=a0 and b1>=b0
 if a1!=a0 or b1!=b0:looser_chi+=1
 M2=tv_cap(r['z'],r['active_z'],r['w4'],r['V']);assert M2<=M
 root_improve+=M2<M
 flags.append({'d':r['d'],'V':r['V'],'T':r['T'],'mode':r['mode'],'rounded_S_static_looser':a1!=a0 or b1!=b0,'prior_chi':r['chi'],'recomputed_rounded_chi':z['chi'],'prior_M3_U':str(M),'tighter_M3_U':str(M2),'tighter_norm_only':M2<M})
json.dump(flags,open('regression_tv_flags.json','w'),indent=2)
print('tV common exact frequency regression',exact_G,'rounded S inputs make static interval looser',looser_chi,'tighter norm cap via rational sqrt',root_improve)
