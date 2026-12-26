from fractions import Fraction as F
from math import isqrt,factorial
from itertools import product
import json,hashlib
from flint import arb,ctx
ctx.prec=260
def ai(x):x=F(x);return arb(x.numerator)/arb(x.denominator)
M=json.loads("{\"K\":{\"mode\":\"K\",\"N\":144,\"active_edges\":432,\"all_edges\":432,\"triples\":72144,\"coeff_groups\":[[-1680,864],[-576,432],[-480,864],[-288,576],[-192,9504],[-144,6912],[-120,3456],[-96,11232],[-72,6912],[-48,18144],[24,12096],[48,12096],[96,864],[192,432],[384,432]],\"words\":84816,\"M3_U\":\"1989/8\",\"naive_U\":\"3105/4\"},\"M\":{\"mode\":\"M\",\"N\":144,\"active_edges\":288,\"all_edges\":432,\"triples\":31392,\"coeff_groups\":[[-1792,576],[-768,288],[-512,576],[-384,1152],[-256,6048],[-128,15552],[-64,6912],[64,11520],[128,3456],[256,1152],[512,144]],\"words\":47376,\"M3_U\":\"204\",\"naive_U\":\"654\"}}")
U=F(-149487786985,310235449024);L=F(-2842203,5000000)
S=10**12
def flo(x):return F((x*S).__floor__(),S)
def cei(x):return F((x*S).__ceil__(),S)
def sqrtlo(x):return F(isqrt((x*S*S).__floor__()),S)
def lower_exp(a,n):
 # independent Horner evaluation of exact truncated polynomial.
 q=F(1)
 for k in reversed(range(1,n+1)):q=1+a*q/k
 return q
def dimer(T):
 x=1/(4*T);z=lower_exp(3*x,16)+3*lower_exp(-x,15)
 y=(z-4)/(z+4);q=F(1,19)
 for k in reversed(range(9)):q=F(1,2*k+1)+y*y*q
 t=-T*y*q
 # independent directed true dimer entropy pressure check via Arb.
 true=-(ai(T)/2)*(((3*ai(x)).exp()+3*(-ai(x)).exp())/4).log()
 assert (ai(t)-true).lower()>0 and t<0
 return t
rows=[];contra=[]
for T in [F(1,100),F(1,40),F(1,20),F(1,10),F(1,5),F(1,2),F(1),F(2),F(4),F(8)]:
 ut=U+F(7,10)*T;dt=dimer(T)if T>=F(1,4)else None;eu=min(ut,dt,F(0))if dt is not None else min(ut,F(0));assert L<=eu<0
 for mode,k,Scap in [('K',F(2),F(25,4)),('M',F(16,9),F(37,3))]:
  a,b=-k*eu,-k*L;z=F(M[mode]['M3_U']);g=[flo(a*a/(z+a*F(1936,49)*T*T*i*i))for i in range(1,9)];gu=[cei(b/(36*T*T*i*i))for i in range(1,9)]
  lo=flo(a*a/z);hi=cei(Scap/T-2*sum(g));assert lo>0
  rows.append({'T':str(T),'mode':mode,'e':[str(L),str(eu)],'pure_trial_thermal_U':str(ut),'dimer_thermal_U':str(dt)if dt is not None else None,'F':[str(flo(a)),str(cei(b))],'M3_U':str(z),'S':[str(sqrtlo(a**3/(4*z))),str(Scap)],'chi':[str(lo),str(hi)],'G1_8_L':list(map(str,g)),'G1_8_U':list(map(str,gu)),'band_cutoff_sq':str(2*z/a),'band_mass_L':str(a/2)})
 q,r=rows[-2:];d=-2*eu/9;W=2*F(M['K']['M3_U'])/d;ratio=W/(36*T*T);n=isqrt(ratio.__floor__());n+=n*n<ratio
 assert n>0 and n*n*36*T*T>=W>(n-1)**2*36*T*T
 contra.append({'T':str(T),'F_K_minus_M_L':str(d),'F_ratio':'9/8','difference_band_cutoff_sq':str(W),'difference_band_and_nu2G_L':str(d/2),'Matsubara_min_index':n,'static_chi_K_minus_M':[str(F(q['chi'][0])-F(r['chi'][1])),str(F(q['chi'][1])-F(r['chi'][0]))]})
# Weighted absent K: scaled difference integers a=3m-20,b=3n+20. If squared metric<=3, then a²+b²<=6.
ad=[(a*a+b*b-a*b,a,b)for a,b in product(range(-2,3),repeat=2)if (a+20)%3==0 and (b-20)%3==0]
assert min(x[0]for x in ad)==3 and (3,1,-1)in ad
def upper_sqrt(x):return sqrtlo(x)+F(1,S)
s5=sqrtlo(F(5)),upper_sqrt(F(5))
a=sqrtlo((5-s5[1])/8),upper_sqrt((5-s5[0])/8)
b=(s5[0]-1)/4,(s5[1]-1)/4
c=sqrtlo((5+s5[0])/8),upper_sqrt((5+s5[1])/8)
g1=(3+2*a[0]+b[0],3+2*a[1]+b[1]);g2=(2-2*c[1],2-2*c[0])
# Independent Arb direct cosine on actual three directions, bracket by frozen rational.
pi=arb.pi();q=(F(7,20),F(-7,20))
for directions,bounds in [(((1,0),(0,1),(1,-1)),g1),(((1,1),(2,-1),(1,-2)),g2)]:
 g=sum(1-(2*pi*ai(q[0]*a+q[1]*b)).cos()for a,b in directions)
 assert (g-ai(bounds[0])).lower()>0 and (ai(bounds[1])-g).lower()>0
uw=F(json.loads("{\n  \"source_sha\": \"783862ff87f7eb6c718546135f47cf6588de19a4\",\n  \"model\": \"J1J2/triangular_400_P_0.125\",\n  \"N\": 400,\n  \"inside\": {\n    \"8\": 1000,\n    \"1\": 800\n  },\n  \"outside\": {\n    \"8\": 200,\n    \"1\": 400\n  },\n  \"closure\": \"50749344244431158046892227119795247589303/88230259082483576300638292378653906249543\",\n  \"G\": [\n    [\n      \"1\",\n      \"0\",\n      \"0\",\n      \"0\",\n      \"0\"\n    ],\n    [\n      \"0\",\n      \"311360867701407023060983/785882824330310093401\",\n      \"0\",\n      \"0\",\n      \"0\"\n    ],\n    [\n      \"0\",\n      \"0\",\n      \"311360867701407023060983/785882824330310093401\",\n      \"0\",\n      \"0\"\n    ],\n    [\n      \"0\",\n      \"0\",\n      \"0\",\n      \"311360867701407023060983/785882824330310093401\",\n      \"0\"\n    ],\n    [\n      \"0\",\n      \"0\",\n      \"0\",\n      \"0\",\n      \"96945589935773087132285133503792337970936926289/617611813577385034104468046650577343746801\"\n    ]\n  ],\n  \"H\": [\n    [\n      \"-33951193253836/28033601701\",\n      \"311360867701407023060983/785882824330310093401\",\n      \"311360867701407023060983/785882824330310093401\",\n      \"311360867701407023060983/785882824330310093401\",\n      \"0\"\n    ],\n    [\n      \"311360867701407023060983/785882824330310093401\",\n      \"-10063071095151844285079878518324387762/22031126080932865220223742475101\",\n      \"0\",\n      \"0\",\n      \"96945589935773087132285133503792337970936926289/617611813577385034104468046650577343746801\"\n    ],\n    [\n      \"311360867701407023060983/785882824330310093401\",\n      \"0\",\n      \"-10063071095151844285079878518324387762/22031126080932865220223742475101\",\n      \"0\",\n      \"50749344244431158046892227119795247589303/88230259082483576300638292378653906249543\"\n    ],\n    [\n      \"311360867701407023060983/785882824330310093401\",\n      \"0\",\n      \"0\",\n      \"-10063071095151844285079878518324387762/22031126080932865220223742475101\",\n      \"96945589935773087132285133503792337970936926289/617611813577385034104468046650577343746801\"\n    ],\n    [\n      \"0\",\n      \"96945589935773087132285133503792337970936926289/617611813577385034104468046650577343746801\",\n      \"50749344244431158046892227119795247589303/88230259082483576300638292378653906249543\",\n      \"96945589935773087132285133503792337970936926289/617611813577385034104468046650577343746801\",\n      \"-106125308783714266181903189572527633621209785475888/617611813577385034104468046650577343746801\"\n    ]\n  ],\n  \"rows\": [\n    {\n      \"k\": 1,\n      \"coeff\": [\n        1000000\n      ],\n      \"norm\": \"1000000000000\",\n      \"raw\": \"-33951193253836000000000000/28033601701\",\n      \"site\": \"-8487798313459/17941505088640\",\n      \"raw_official_total\": \"-42438991567295/56067203402\"\n    },\n    {\n      \"k\": 4,\n      \"coeff\": [\n        1000000,\n        -13474,\n        -13474,\n        -13474\n      ],\n      \"norm\": \"955464284198514918522468792725524/785882824330310093401\",\n      \"raw\": \"-32868123579366942000799502006758374728157109336/22031126080932865220223742475101\",\n      \"site\": \"-4108515447420867750099937750844796841019638667/8571233658480715277300914417430293130405223680\",\n      \"raw_official_total\": \"-20542577237104338750499688754223984205098193335/26785105182752235241565357554469666032516324\"\n    },\n    {\n      \"k\": 5,\n      \"coeff\": [\n        1000000,\n        -14489,\n        -13339,\n        -14489,\n        218\n      ],\n      \"norm\": \"768494463349316035040457671744388083167900226190040265/617611813577385034104468046650577343746801\",\n      \"raw\": \"-943600085442019443693530739749676226153203459390831262914/617611813577385034104468046650577343746801\",\n      \"site\": \"-471800042721009721846765369874838113076601729695415631457/983672913087124524851785819832816746454912289523251539200\",\n      \"raw_official_total\": \"-471800042721009721846765369874838113076601729695415631457/614795570679452828032366137395510466534320180952032212\"\n    }\n  ],\n  \"nominal\": -0.501915\n}\n")['rows'][-1]['site']);lw=F(-5283923,10000000)
non=[]
for x,y in [(F(-49,100),F(0)),(F(-83,200),F(-11,20))]:
 e=x+y/8;assert lw<=e<=uw
 V=[-F(4,9)*((a-4)*x+(b-4)*y/8)for a,b in product(g1,g2)]
 non.append({'e1':str(x),'e2':str(y),'e':str(e),'F_nearK_minus_M':[str(flo(min(V))),str(cei(max(V)))]})
assert F(non[0]['F_nearK_minus_M'][0])>0>F(non[1]['F_nearK_minus_M'][1])
out={'modes':M,'rows':rows,'contrast':contra,'weighted_nonwin':{'actual':'J1J2/triangular_400_P_0.125','U':str(uw),'L':str(lw),'q_nearK':'(7,-7)/20','q_K_absent':True,'g1':list(map(str,g1)),'g2':list(map(str,g2)),'relaxation_witnesses':non}}
raw=json.dumps(out,indent=2).encode();sha=hashlib.sha1(('blob %d\0'%len(raw)).encode()+raw).hexdigest();assert sha=='140752c6ebfc6067d84b1d9ec561a05e1401dc5e'
print('independent exact all20 mode/10 contrasts, six directed dimer Arb and nearK weighted nonwins PASS',sha)
