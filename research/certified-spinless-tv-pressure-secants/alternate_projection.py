from pathlib import Path
txt=Path('verify.py').read_text()
exec(txt.split('R=json.load')[0])
# independent vertical-envelope elimination, never polygon clipping.
def hullmax(lines):
 vals={}
 for m,b in lines: vals[m]=max(b,vals[m])if m in vals else b
 H=[]
 for m,b in sorted(vals.items()):
  while H:
   M,B,s=H[-1];x=(B-b)/(m-M)
   if s is None or x>s:break
   H.pop()
  H.append((m,b,None if not H else (H[-1][1]-b)/(m-H[-1][0])))
 return H
def project(ls,cl,cu,el,eu):
 lows=[(F(0),el)];ups=[(F(0),eu)]
 for a,b,z in ls:
  if b<0:lows.append((-a/b,z/b))
  elif b>0:ups.append((-a/b,z/b))
  elif a>0:cu=min(cu,z/a)
  elif a<0:cl=max(cl,z/a)
  elif z<0:return []
 hl=hullmax(lows);hu=[(-m,-b,s)for m,b,s in hullmax([(-m,-b)for m,b in ups])]
 for m,b,_ in hl:
  for n,c,_ in hu:
   diff=m-n;gap=c-b
   if diff>0:cu=min(cu,gap/diff)
   elif diff<0:cl=max(cl,gap/diff)
   elif gap<0:return []
 if cl>cu:return []
 xs={cl,cu}|{s for _,_,s in hl+hu if s is not None and cl<=s<=cu}
 P=[]
 for c in xs:
  l=max(m*c+b for m,b,_ in hl);u=min(m*c+b for m,b,_ in hu)
  assert l<=u;P.extend([(c,l),(c,u)])
 return P
def calc_alt(FS,d,v,t,secants=True):
 l,u=FS[d,v,t];cl,cu,kl,ku,sl,su,el,eu=thermal_bounds(FS,d,v,t)if secants else (F(0),F(d,2),F(0),-L[d][0],F(0),dim(d),L[d][v],F(v*d,2))
 ls=[(F(v-w),F(-1),-z)for w,z in L[d].items()]
 if d==2:ls.append((F(v-6),F(-1),-F(-4078499,3600000)-1))
 ls += [(F(v),F(-1),ku),(F(-v),F(1),-kl)]
 A=[(F(0),F(0),sl),(F(0),1/t,-u/t)]
 gamma=F(1,2*d)
 B=[(F(0),F(0),su),(F(0),1/t,-l/t)]+[(-gamma*(q*v+r),gamma*q,z)for q,r,z in anchors(d)]
 ls += [(a-d1,b-e1,f-c)for a,b,c in A for d1,e1,f in B]
 P=project(ls,cl,cu,el,eu);assert P
 emin=mn((0,1,0),P);emax=mx((0,1,0),P);smin=max(aff(a,(0,emin))for a in A)
 def feasible(x):return bool(project(ls+[(-a,-b,c-x)for a,b,c in B],cl,cu,el,eu))
 lo=smin;hi=min(mx(b,P)for b in B);assert lo<=hi
 if not feasible(hi):
  for _ in range(24):
   mid=(lo+hi)/2
   if feasible(mid):lo=mid
   else:hi=mid
 Cmin=mn((1,0,0),P);Cmax=mx((1,0,0),P);Kmin=mn((v,-1,0),P);Kmax=mx((v,-1,0),P)
 neg=max(F(0),mn((F(v-2,2*d),F(-1,2*d),0),P));M=max(F(0),1-(8 if d==2 else 32)*Cmax)
 return dict(Cmin=Cmin,Cmax=Cmax,Kmin=Kmin,Kmax=Kmax,Emin=emin,Emax=emax,Smin=smin,Smax=hi,neg=neg,M2=M,strong_prob=M,staggered_nn_lower=1-F(4,d)*Cmax)
exec(txt[txt.index('R=json.load'):txt.index('# Old official')])
keys=['Cmin','Cmax','Kmin','Kmax','Emin','Emax','Smin','Smax','neg','M2','strong_prob','staggered_nn_lower']
# independently exact coefficient DP checks all156 references each size
for d in [1,2]:
 m=N(d)//2
 for r,w in product(RR,WW):
  q=r+1/r;z=[F(1)]+[F(0)]*m
  for j in range(m):
   z=[sum(z[i-k]*val for k,val in enumerate([F(1),q,w])if i>=k)for i in range(m+1)]
  expected=sum(F(comb(m,k)*comb(m-k,k))*q**(m-2*k)*w**k for k in range(m//2+1))
  assert z[m]==expected
 print('canonical exact dimer reference coefficients PASS',d,156,flush=True)
for idx,r in enumerate(R):
 d,v,t=r['d'],r['V'],F(r['T'])
 for FS,sec in [(orig,False),(old,True),(new,True)]:
  a=calc(FS,d,v,t,sec);b=calc_alt(FS,d,v,t,sec)
  assert all(a[k]==b[k]for k in keys),(d,v,t,[(k,a[k],b[k])for k in keys if a[k]!=b[k]])
 print('independent vertical projection exact',d,v,t,flush=True)
print('all54 exact projection cases and 648 endpoints PASS')
