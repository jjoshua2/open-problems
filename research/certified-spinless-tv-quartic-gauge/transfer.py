from fractions import Fraction as F
new={1:-F(51507572943109,10**14),2:-F(91807,300000),4:-F(849311,4800000)}
old={1:-F(2541499086547,4800000000000),2:-F(1603097,4800000),4:-F(71337,400000)}
Uold={1:-F(285097013,625000000),2:-F(2891613809,10**10),4:-F(1597047107,10**10)}
Uci={1:-F(46031047701,10**11),2:-F(145573223,500000000),4:-F(4003314469,25000000000)}
for v in (1,2,4):
 assert new[v]>old[v]
 print('gain',v,str(new[v]),float(new[v]-old[v]),'gap_closed_CI',float((new[v]-old[v])/(Uci[v]-old[v])))
for label,U in [('audited Slater',Uold),('CI separate audit dependency',Uci)]:
 for v,k in [(2,1),(4,2)]:
  for T in [F(0),F(1,10),F(11,100),F(3,20),F(31,200),F(4,25),F(1,5),F(3,10),F(1,2)]:
   cap=(U[v]+F(7,10)*T-new[k])/(v-k);c=1-2*cap;m=max(F(1,64),(1+4*c)/64,8*c/64,1-8*cap)
   print(label,'GC or ground',v,str(T),'Icap',str(cap),'M2',str(m),float(m))
   if v==4:
    mcan=1-8*(U[v]+F(658,1000)*T-new[k])/(v-k)
    print(label,'canonical domain',v,str(T),str(mcan),float(mcan))
for v,u in [(F(5,2),-F(2416581227,10**10)),(F(51,20),-F(2376926877,10**10)),(F(13,5),-F(1169231737,5000000000)),(F(53,20),-F(2301141673,10**10)),(F(3),-F(2068200217,10**10)),(F(61,20),-F(2038507277,10**10))]:
 m=1-8*(u-new[2])/(v-2)
 print('off-catalog ground',str(v),str(m),float(m))
