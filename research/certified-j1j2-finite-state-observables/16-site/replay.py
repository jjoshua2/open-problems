import numpy as np
from scipy.sparse import coo_matrix,diags,csr_matrix
import base64,zlib
from itertools import product,combinations
from fractions import Fraction as F
from collections import Counter
from math import isqrt
import hashlib,json
L=4;N=16;P=list(product(range(L),repeat=2));I={p:i for i,p in enumerate(P)}
ss=np.array([sum(1<<i for i in c)for c in combinations(range(N),8)],np.int64);ix={int(s):i for i,s in enumerate(ss)}
# Full K=4H spin-1/2 exact integer Pauli matrix on all 12,870 Sz=0 basis words.
def mat(w):
 r=[];c=[];v=[];diag=np.zeros(len(ss),dtype=np.int64)
 for (i,j),a in w.items():
  assert int(a)==a
  if not a:continue
  f=((ss>>i)^(ss>>j))&1;ii=np.flatnonzero(f);jj=[ix[int(ss[k]^(1<<i)^(1<<j))]for k in ii]
  r.extend(ii);c.extend(jj);v.extend([2*a]*len(ii));diag+=a*(1-2*f)
 r.extend(range(len(ss)));c.extend(range(len(ss)));v.extend(diag)
 K=coo_matrix((v,(r,c)),shape=(len(ss),)*2,dtype=np.int64).tocsr();assert (K-K.T).nnz==0
 return K
def bonds(dx,dy):
 out={}
 for i,(x,y)in enumerate(P):
  j=I[((x+dx)%L,(y+dy)%L)];k=tuple(sorted((i,j)));assert k not in out;out[k]=1
 return out
B1=bonds(1,0)|bonds(0,1);B2=bonds(1,1)|bonds(1,-1);assert len(B1)==len(B2)==2*N and set(B1).isdisjoint(B2)
K1=mat(B1);K2=mat(B2)
# Independent geometry by unordered coordinate differences modulo L.
for i,j in combinations(range(N),2):
 x,y=P[i];u,v=P[j];dx=min((x-u)%L,(u-x)%L);dy=min((y-v)%L,(v-y)%L)
 assert ((i,j)in B1)==(dx+dy==1) and ((i,j)in B2)==(dx==dy==1)
def perm(f):
 p=[I[f(x,y)]for x,y in P];assert sorted(p)==list(range(N))
 out=np.zeros(len(ss),np.int64)
 for i,j in enumerate(p):out|=((ss>>i)&1)<<j
 return np.array([ix[int(t)]for t in out])
gs=[perm(lambda x,y:((x+2)%4,y)),perm(lambda x,y:(x,(y+2)%4)),perm(lambda x,y:((-x)%4,y)),perm(lambda x,y:(x,(-y)%4)),np.array([ix[int(s^65535)]for s in ss])]
id0=np.arange(len(ss));G=[id0]
for g in gs:
 assert np.array_equal(g[g],id0)and all(np.array_equal(g[h],h[g])for h in G)
 assert all((K[g,:][:,g]-K).nnz==0 for K in [K1,K2])
 G+= [g[h]for h in G]
assert len({g.tobytes()for g in G})==32
def proj(char):
 signs=[(-1)**((char&i).bit_count())for i in range(32)];seen=set();r=[];c=[];v=[];n=0
 for i in range(len(ss)):
  if i in seen:continue
  orb=[int(g[i])for g in G];seen.update(orb);z=Counter()
  for t,s in zip(orb,signs):z[t]+=s
  z={k:v for k,v in z.items()if v}
  if z:
   d=abs(next(iter(z.values())));assert all(abs(v)==d for v in z.values())
   for k,w in z.items():r.append(k);c.append(n);v.append(w//d)
   n+=1
 V=coo_matrix((v,(r,c)),shape=(len(ss),n),dtype=np.int64).tocsr()
 assert all((V[g,:]-(-1)**((char>>j)&1)*V).nnz==0 for j,g in enumerate(gs))
 D=V.T@V;assert D.nnz==n and np.min(D.diagonal(),initial=1)>0
 return V,D.diagonal()
blocks=[proj(c)for c in range(32)]
assert sum(V.shape[1]for V,d in blocks)==len(ss);print("BLOCK DIMS",[V.shape[1]for V,d in blocks],flush=True)
# Exact symmetry congruence of both Hamiltonian terms; independent reconstruction
# of each entry from original K and group orbit support is already V.T K V.
small=[(V,d,(V.T@K1@V).toarray(),(V.T@K2@V).toarray())for V,d in blocks]
def gram(A):
 assert A.dtype==np.int64 and np.array_equal(A,A.T);d=int(np.max(np.diag(A)));S=2**14
 while d*S*S>=2**51:S//=2
 assert S>0
 X=A.astype(float);buffer=max(1,float(np.min(np.diag(X)))*1e-5)
 for buf in [buffer*2**k for k in range(28)]:
  try:R=np.rint(np.linalg.cholesky(X-np.eye(len(A))*buf)*S).astype(np.int64)
  except np.linalg.LinAlgError:continue
  # Guard all partial dot products and R^2 row totals in exact binary64 integer range.
  sums=np.zeros(len(R),dtype=np.int64)
  for k in range(0,len(R),128):
   t=R[:,k:k+128];assert int(np.max(abs(t)))**2*t.shape[1]<2**63;v=np.sum(t*t,axis=1);assert int(np.max(v))<2**53 and int(np.max(sums))<2**53;sums+=v
  assert int(np.max(sums))<2**53
  rr=R.astype(float);Q=rr@rr.T;assert np.array_equal(Q,np.rint(Q))and np.max(abs(Q))<2**53
  assert int(np.max(abs(A)))*S*S+int(np.max(sums))<2**63
  D=A*S*S-Q.astype(np.int64);assert np.array_equal(D,D.T)and int(np.max(abs(D)))*len(D)*2<2**63
  m=int(np.min(2*np.diag(D)-np.sum(abs(D),axis=1)))
  if m>0:return m,S
 raise AssertionError(("Gram residual not PSD",A.shape,d,S))
def dot(a,b):return sum(int(x)*int(y)for x,y in zip(a,b,strict=True))
def Q(a,b):
 signs=[(-1)**(a*x+b*y)for x,y in P];return mat({(i,j):2*signs[i]*signs[j]for i,j in combinations(range(N),2)})+diags(np.full(len(ss),3*N,dtype=np.int64),dtype=np.int64)
def D(a,b):
 out={}
 for i,(x,y)in enumerate(P):
  j=I[((x+a)%4,(y+b)%4)];k=tuple(sorted((i,j)));out[k]=(-1)**(a*x+b*y)
 return mat(out)
ops=[Q(1,1),Q(1,0),Q(0,1),D(1,0),D(0,1),Q(0,0)]
def ceil_sqrt(r,scale=10**12):
 x=(r.numerator*scale*scale+r.denominator-1)//r.denominator
 z=isqrt(x);z+=z*z<x
 return F(z,scale)
def dec_lower(x,scale=10**9):return F(x.numerator*scale//x.denominator,scale)
def dec_upper(x,scale=10**9):return -dec_lower(-x,scale)
W=json.loads("{\"2/5\":{\"n\":573,\"s\":\"c-obhZ)nw37{`D2-fiC8^sYaStmU7WHVI>~x$cW}R`|kjGgpRCZ<2y2w-H$MMuYxggMy$H?M?Ov3dD*)BMPFVXdBLI5DF1$EOf)!=I(5YyMfR7TsmKTxOU&1`#a}3=lS=2zRx)oiTyH3{F^G;kMHnVtQ5J7$g5n1tXIf+iO40+zNE~)<zY;PF)icSurDogI<LQ?;}>?-iXP%I7uMV49OTBsH+E#hxIpx)9|hTWF?`R2v0CK64f7fCdqo&$Wq)4$z|JYhAN7Au^0UCPAG>B9y%)uw4ks^_PJGi2u9%-LllPR!@x9owBe}|-;>61@xGc!|*wZ5W_~o2)GiBmXkUSS<zR8JaO&HIWsb~G2lelJ_`kxd#QWB^7GWpke<S&JJ>>qLXq2S~<CHARa&d-VbobX`U@f*G4QXg5T?x!R^GlG+9sYl{HEb-<135l=zja~D@cdPJXuhcjBt_pIDjbe|7hpgzG5u9Rgs}t9nGIfvt@M4|hkvP06{$SUT#2f$Ci2Y-NyGhC4Jz>69@KP=LQXEZ4J_@pLLiDzZ+_3ELlsc^wKWCjhaBg1m*&uRFPQHf)$5j%C3Bl3YFrJkC<?btKhYt%5K8nK29*^c6-bu>bPqe?J9lNK?@Kn9STN%Myg=443qXmcG&k3%Ig6AgLuk|z{`%_YPYR9C+dDiJytzutB>Uy{gKjp<A?Sn&t(^kQ`@|*I1m4k~*!YflE5B}FW{5U4@$jG|#cV6;2C;Rjsn3cG;NIdF<C+i(P)VisWzSS!JW+neM(g&x+9zCa5_)zNwJqrXMwenpp{j^5-=W5>%iBoSW$w%6`Z~R~0^6t5p1pnTBvM6}>?mI~t9#MNIopW=}JCOKQ3SY9mT;6qO1s5Z7&RO}+$*6KVpA$PqL@p=qEv@JIQcu(e_kcF3Kdswdc~7knebiy6@Y;~*^X41mUcxvi{TJTp5WdL@4`M&^=xdaBURL5)<;2N5-#d3{Dvq1JzZ2;zRdTNK`mA$bQMopGkLM-s4Z`br$=@2`&kh++%7~vk0)e0S-u`@d+$wCQ!RF6@WEI#QzHg~AeP3>`jO5sdyvjZLdN}`QTi@MgmD_x4;Njp$*Qm)I-D>9|$3EoPhaCI*jxW1BzWb-mKl_C_TD!~a+xnbUD)Y!OkK7L-K92=J9czronbnn%T`w-NPVo6PwtrEN*|Ya;W4>RuScZ>u+x~6)Ou^t+hV-4C_Pw;rkhb@<b&mdZNp$YY{U$fM$2w!rh2ZA{*6BXoXq|0*k1+>&uAOJdnx3_D*w_5NCGg3w|B3dmdp;left~oP{;2=>js5t;I`(51`q7J>_=P{KhTAWX9v;C3ddMgE13$!Z<&D!(K3FIJ$!HSE@%_fy#gRO50FTV~theu@-`MxP;o<@Qi0?!5&Cd2iHs5=@bwF^*H~X<C_e4vy4?P!7ExaObs8ixcd^nH1kZ1g2{@^1`QN5w>@sI7s^H-M@47@=75*J4NKps3259+R@=e@t9I8e90^_g88e!4lr1Mwv;)NREL<}dR1KVvw(ZOH7u_~EY+9<U2NPrYR4?0+!E2ljD(?{(?u{DH#@Bfg<N@Q?fu&krgqA{<bEzrS;r-KXA~cg4CVZ|Gru<D1Rar$QZ3kJMRz|KTXlbuSnXonAE&#g}>}E}Pa_=i9c-&YeDF9jI@&-DH|Sdo8N(J8!bYwj8p0-P~fGa3I$h*`s(MF4%=${M*rE>)4AO;G2ArXRUkkN}l1x17{XRc_a=~KfV(AgI#y5ABy6QpNmGVPLX?f=U7xX;D@*k?6R8_yb4~(ANgV)yx>3i06*+wee;3pC|~%^x$IxD!ET25Nj&gV`v!c$x$ya>l*Rer^$k(J;1kvrkMu=wg1;p{!u;w_?zZ>Vu@ljL?GNxWxPm8`hlhz<iB|(};UByVE|CLQ@Gt!coM~SHpYXKy7v{U=o`oLvQ}5UfPRT2LTB@gjH~2?+6TZYRcnyBQZ}!9E;F&nVN939PT2JsU^+_C%gHN#o`{7k^h+g6V4#6+@0>|LQ<0tS7UWq6EPzNRa27TaM`3*dSW7df$dBkt{0$xBK{DXV=P5A}8@teMZ9_=gS6Z_Z)Zs1+?5HI+Sco1KBk~}LP>ivWK!zaWOf6+_+!5e)LykU=?LqCEK!6Wver*!`g_<)D`W<Mi*3jbW~`(Z}zvG4@==l(=p(iia`UZPIHXQ@uYI(n%i?qBph@J1c8A6!vq*ol4Ei+!BKxvE$B1bguZ|5!&a?^E8F@Hr!V$vW>qc$$&>GJL~+*2xR}jeeD59eL!igY%hZJn~0FRL|4{{g!&7KDY<)-lAT$ZoxJ0Def<f)FJ&GUZY;o=gq@s*u!|=_Q9zC!aFaYYLDKt@D4nP{m7$_b@sEbX-h8R4~-Lg^nCB!Gkr@^|Baizzq#kq7vNp^4?8#)Ir;$dDn}m46Y*vw&cu`al0W=q#2?<p@DC$?p5OQM<pTN_{#F_N\",\"mu\":\"-83/10\",\"char\":0,\"trial_hash\":\"6e6492e2780e9b909b4d6361d24314a3d70c22874709d630d5cb21c8d7429c81\",\"lift_hash\":\"ff2f3fedb810a9865a5dc65a4ffa46e8e8cb677c1233862c37757a38270fb6ee\"},\"12/25\":{\"n\":573,\"s\":\"c-oDaZD^KN7{~W)&t9}}n||mCsfZj-ZDdp~TC<TxgRn5lgfO(oiqzgfA*pC2l$01+U&1mhiOP(G3W6pP62m!bf-gyZFwze#buX^@Jlleu`zM_r9`gBexX*oE=X(2J|LfdOWm))@XKOB7PmhNm&)MU6wdBerZ@GN74rKdzotHh9Rp?ynl}Rrry*b%Bn!RVAU!V4o>(lu;tqN<rN`6g~zd4=Xo;?>8|0(%1Ia_OVUS4sGWO}7+?f;*=f0XUlWzXm}WzT1%-=aA1b086q;~!O=jtBqo>x}H;XTRckJ5iTvJv(21<~N*>=lrqkJ#suxmwZupEKBsqnCfku`8;r0lzsfUMSA7RUq10Zm&n72>Ri<REcIKt>U&Ok$S2|?j&s7X<*+j-e@3NOQ2pKa?%#s^13x{&LrHedtN)2(aQxyw&Z$*jr1+^^aT727*P885Qh$uAZll_tt2k?flU~)CxP}t>GVie8Apbkm->H6?C4Y<u_fINr{B2NPs}#Tc{=DkkBt7KF!#c%-U){<#aW+eizOE6z$=m#FohIB=t6s*@km4#zZ%EG#%6G5yS0wV-t-6k@KRMTY-l}@J?#5$9VxA5OA8p9xVtvntvIM_)znHiWn3u~FJX)8SN9I4zC(oCBVvY<;e^mJ|B>E_qz}tA@+59=8xGTi_HOiCgJfeIQ#JknXLq5UZ_+P90OEH1NGU2OAI7{(Ui|%<P#nY{NHwfqEH{Uy5SKpgb_XY6Zrg+RR1M+W@?0Bx&zdG6N*L)yfbCr)O@nj*vhwdBS;~EsN=WUJr8W8{boDSI;k$*!vw^#SuUg>*<e=ha=A(!9@<G(`vJeas|mSiVoe@yq8y!zOF*6N&;f1aoQnNJ*#{l{*lzAv5k>3Tm$-+O(!FPm@r6mOm4ww!sSR(|xzf7aQF`<?IU&AJD)>pRSS+oA6%?k`R1!xfs#-Rj5GK72M`ejU>MB|l5`Jv&J}cuIBY7OyUqUTtD7H_MLCPo4WnF3y|3zw??a=D(uOJ(J)|%eCu!yhV9$6|c9de$9$|slSVJ@k*QrvH|nr<)M>q+Ynwnu|4cB>im1+{29-M{Y{5Mhrixa70IE8yyZIH3YpxqJ}~i)f$+Tbn&AJoBVj%KVQ}b`1>rp8&_fPA<j~vN9y)yTkAX2ZTo?4O$_ja+&=>6^$3AlRy%W|u=Z5o3^%)Ok>)!QMkzX@9rUrg%3kaz=na%IjVPd}U{oUcbD?{Zs=7QYHuTM@q?>Qd)fA;x+w2f~BX6am#kIvooS+Kvh_n(RNhew0|`(6qNoYxide#45OkDcMhfUN5Mp<~cnvgP`Ko1acc`rWHrqBt)2nZ@gP96xd6Kk@J$|M3g^*u_ucBA%y@ZJt<Dcmx;Np`PFm{E)}lThB%H;63#}m`z;dcwX2xJ(4F6;F0}n*M#SqdqRB|&m4>JM}FU38|3bKGw8kd$N31CJfnZXpQATNdf0iaRC`g}(5K{&{BRz1q0Yp`{=8j{QNLmDf!$esJ`Fb|c!B;UFRa9YJa{A@^c{9qts0E-K;M41Klpd{ib8}3@=IRm+h@KUi{y8G6679l3I5;sR8NEl{KC%tABUUa!q+MzeBdAFpV$;u&hOqaCE^?UgZQWq`CRjG&?8>@Z|CyB{8wi;QTIJ{!w&nM_lBGA1zyPdkv=<E-y79=ePht8-#!@Si+(0APyTs!V%_{(@OM#DxKYpS%;Na<)u_L>bcHyl9t&}OusGED+vT$&e~bt6f?wDrzTtiSk-zu>zNr^=cHdK1>I^S-y<ZvOggg}L*G2K*SK03UQND@u=gXQS|F`Y@YhtBuzz=y_b~4l%UIj1Ik9x5WUWlK1fFJaD|MG(Bs9wa)x#;gLEuUD4lY9`T=LUSix$ya|zl6Hp^!e>kz2Fnx8;{IIa6-Jq!Ty1xcZB{w60TV2dp^L+;0m5#A08%e@CUp_eDE^3L=IfRzsw_W=D7ks;c3qo_Tg*z8$0OJ@AwT)sVjU++~5uVF>k_`#09Ux55$c=JPw}86MRIS(RV+=yYwe{Kn^~|5B!H$!6A0Z12_b~;0qjslN3LJU+_vkiHAM_zt{uk<~Q&Rj(JZ$sUva27w`h|;2+$>Z{`>LCT`{ic05<8C;p)aZs1+)kT3X-e2`ywk~*6YegB~T@Co@OUhGnT@WvbjZ}{VLm`Cs-c*H;KFdxAOJj^rttnexPbE)4C+>_`(cmn)$f1)p$i^LBv(Wl^(KH)uf=_Br6%suc%AEOVh=rjDpKm5f%&f#3!HJ{)w@em*HvCH=<-<R+?D}2d&z60TDR_@F24f?#NF7P+@EysK0k;4zpXP@<}m9wM!5&gitrJv{z?g4yn(XZ}XaLxA=_ZL?Bka-TT(XZG`?ZapI!&<686wP0F=iu)TMc=dV4m^ne$YYQ9=%e?=H&dc~IZxQ}`Kfb{cP-2PH*fy_=AO%3fOp|P{NP;Vm;=aLjyh5&^36(~$tU%te#Fa4JbV|!Kdi+0U{(01=U?6LI2Z\",\"mu\":\"-411/50\",\"char\":0,\"trial_hash\":\"eeef4317fd9fc41949e399d6dc247a0bb36f143a9632e18efe4fb273989c8665\",\"lift_hash\":\"bf3757848c1e364b37c4cd56a97ca715e7abd7eccbd0fc5897038918d9551d19\"},\"1/2\":{\"n\":573,\"s\":\"c-oDZZ)nw37{_<F-FvrL-o@sk8eLpSrf$yM<^)Zawiix((~Dw|DKsR=SyM>rML8rP2<^|SB^3ijDvZE4mh^{exXgt#E@1;B)D^8e!+Gy^=e;-Bb3ViKrNjKaIsDFfp7Z?sKHqarti-;EjOn6%rS9MT7UK)Zt6aGor`&wG?B{+<N@YLQD-pej=&g3+tXnS=`3aeymHE)V#Xwy6RqOtvCH|Lp>s#G_PU0Vz|3$Koj@V}({J$=KYu*RMPxP9lZs>26IPh~S5Rb-B+@Uzo!!PV(m;J6wzE1_}5|@9?SGmN)d^WI79ttAIf4#`(B!7zMGTE;zActRh!DU|T<4>#Tv2S$%Hz8bS1y@t@&$uiQSImtWu~Q!43F62Ijx`^pvTt7G*{3d$2kl#xS6u!qcu+etf;Ww$AS3%GWWRiXSIZ=C$kBhB+<cYvM@0B&R_2?87oyT<sQ|BJ1NoX2oZxrTjTLU}m;NTMY4LA`_@j6z3)n?}Qv6K@_yPa5?`NcL&C;Lfk%#>OoQ$}!N#bl5xqsZKeN!R)TPrw-OTF^qM^@^gdReiX6db2Szen)MHzIY72oEMDjv6<1y7funlbQe?l|S-QXXZQHSQ+v4wf_2rcsL)p599*(2<6f0!1<&6r{|TPFVVogC@cEPD|ND8sl=ICfPX@~nG-qX=a}SaO6r`Gc<Y3BH4pl)e4CK_OHT5T6#Ujo9#RYN(?;Q!g2Y1~)JQ*d2KY^RJrdwI<=Kir{X2x$m0u?1epV%Ndafw`HD7wZl*{=tBD}p{@Th#KeG`>9lM?T&)ITQY;FR#M?$a-PkQ4vZkCfygCHir>|G+<Y`hJK6c%mTxiVwYK6$AH=h1O>zUcJY}<^H1ksDDv8PgOqTM<#HuOGtjxf&ACYI`6;<;p<l6o4Clu<^G%yI}^h1nxA^vKOyU@<bE_Axc9Zo`MFizVcNI-@}A=U(ky-0Bm0g>KZfQzg%24=<@|+ry5&7vB|JDTJcT{hyG1V{`O-Ws3hW=+cTdF6Tj>3r4&1M&W#6=%0}=6eh178%kk3xx^-WU0c8R-N-o@|_BXJ&cMD*2Bi|qHb{XhJXjX!>AmDrv(g)7t6f%oi;dvfR@uX3jc4atX}vrM%#SY|8Nng3Tmv~hQXIn=h@>>-C9a_Aw4UhXer_^v(181LP0cK5cJ{FBQkym{o9N3Qph#dGGk?f=_)n`iv2Jns3``leO*(^KZ})2`tM$8XK8Kl8X%xc3)hzz27j+{f=;oBJOgFn=1>7}7e1ZN0fM>g`+B<?QdX6Y9G@^MCd8cG5lCYyO@bHD<(4X1yV+xzbK7^!kn&BR;h%?dhLBw84u5KZ#f4(fElQ|A~in{KqfsV;4V(i+E1mWrz;p5nN!0dV)XjLmq2h&3g4<o%+A^dft=c|K$@8`0_3f;F0<J;)ct$<2GJgTJZ2kep@~;y``H?Z_PKiJY4dRKK{J+M~kP2opT4O{}(s(DfuHm>_=UwGjTD$t81CpZ`eEWkkzMcubtTN0{u%~7>NUU@JK%BJM475ans8KeS7w9+b6cX&cg%wB`@^t_e*^FE$xQSEw8w7dc?y6eqks3gE9Akv6zPs{A2%JS8bmC5B{{+;~V;e_^1#0y!VXxPrUSB!`NeU^E-a6^!kIorEb_^{@crq9xu%Ei|ex+(Ue!`qo3G#=!=Y(FZ!9h965f&&h>tWgOzrpK0jprxbxycufNwGwz!^s(eilZbF25?e?H>*qj(@M_=R2KYf4Od{^AGtre4%p`<}W|XL#}a$)Z<B^6=8-eO^5H_4V+DxsiMmXZ653Pp+@g&Pn<P{E)ZNG2=ma6}(VC>cu>GA%5xse$ZomXm`x37jd&M`fqQrn;~(M58~8w1HNEi_<XS5;<)hd6ZQ^s^@2}WS3Ghqf)nB;4(2aK?Pm1Ok&4Le`g%UV%is#0U>+VOZ}11aMSSowxI_+I!M~hG;7rdI@Ci@r`NBMW4S!<?efk~0!6|ixPl+46!9U8I@Fj7<Yw!bc&)?S^kAr9O1Rqgn^tGShUHX$eAP1k~2mZsW;1Ijy0UUx~@CA;+Nr<1oFL))N#6ur|U+jT%<u~vQj#($4)RDO13wQx}@DJ|cH{}=nCT`9R?C7~dJ?HOlP7mC`yVxOL@E!Rezwjh=RzB4G2la<f$S3h)m->S@&Oz{oKe`X+5qt<9@eezkkKh9y<{y1V_!R!R)As}SB>E4Y0RP;d=u6H;;)j>$Q}9Wju#R2&i2E1k9(bdV(Fa%b8Ghm){^B3|u&>%xKEYq&AwJfz%lnk~C49~ZU$V|S5T0h_z6{@>&pLI1zp<}!tRs&cey~6DjKy;+z55aUz<EnQ(I4CccyH0K+PC1E_Z0URM*5KR9A2Yeu@{<$&+vzFTid92{=z#qw{?5(S$GE?#DC<m$2$7x^;}!*<xBH~9o;{)?~=j`k=yg8?{Dt8oD1+S{D&XxiyY?w@+wCisT28TB+ulN`cgmQWh5Tn#qbX!ac&-Ze-2>(0kdXwK>\",\"mu\":\"-33/4\",\"char\":0,\"trial_hash\":\"b179b08ee9928fe5e561ad0ad08a62cdb655c92acb66cdcd1a7bfef12c136c78\",\"lift_hash\":\"d6d1065e4b0f18dee846c689a98ce8e511cba8f118391c1bf35707a4c8263490\"},\"13/25\":{\"n\":573,\"s\":\"c-obiTZq(E9LHy7$GPnGQ0jCuiV8*}7ab}}w#X1kh#~_M@}<{aq>W^w(vZr9E?P-eD1ohF3f?e7Tr^uut#wG$HR>Tj4A<So-C13n%kEAvzw;S7-#kps%i)~!JLh-%{=UESpK{fH5%+V`>NGc>aPz2}7pwk{bI7aQxEq_@dPVMwie7#dIoC)&@5Y4K9dq-HtS4kWCihN?e-ZHuy9UKx?2Ef`pIc9f|1)HMP5dc0xOa*hZ*e1WF3Guew|~jaIhU6_bG}FPVP|u|AN3#m%7J{c-!8a8FLvS={<OL=gvY4FGbVm1ev$z^VsDekF~2DCDLEGvoGA{~{>gxS8JWk#p5B1I;Q($Tfx1WvuA0R!*3U~mC#1g95{F9l#y|9?1;-kXs@%(dLi`yD#6kUziF`@?$O#^%$oZ7utx5cd2~N1bAbb;VfR{?3{*JiyF{uyb*MzK}6Mw5xXIZf;Ew~sGJ|ZqHlCOR@UUlP2sqaz%Cw*d%;$cG0wTOQivA17vR+Kzz-KQkad6C0z;;=5@5BNDJ>nCJBRqSV-xE*!lpzviWkgtl^t9(+D{j%f>zq4|FgWx79ern%HN&MmS0XOazUOO-Qibv&-xa67j!)_dz^v{R-L-c?0a8>-v1kPjEaG)P)Ux~@S_Lqv_HX?drQtwfz*GRyxbOZj01o}=~<dmNk2hEb_c%Ytga<B5I#tVG~dB3E@?ta1VCBbpF0YCK!zeL0z>>iMM+8y9Geg9}5O$6+?D)GjCa9<4YOGe&(W1>g<iq_dB!AFb4za;%7C-__^cvL>r_lLeG`o-V0jN{S=n}vV%o|R&ET<lX`$;$gSE9Xnn7f0mb(&+o48sLd0nNLVx4ApNW@EsG8cS%g@Me(M6vmkmx_LTztv?;(Rk-$4JCiPvGIxh<DFUo#i>NX?q<(%A;k@>Lrt#ZS%UJyHSVn5><c^{>PpNZcIc?ay1??tWKmGV86m+xWfaD(*aoYZ4z9X>lMcC||Xg?GB-dv;8CaE9;{`q=N1a|MZ)#_3w%{?NT^CjGeS_qXDWI#T}Y6S;vvU+j}Swo8BMkvJ32Ba*)p;&+$i0sdjc&yB7?Kh0a@R-d(b=NmTO`-*w6qr(K-e{z10UiaiUhrG%yc*Gbtzr>jM)LRzW*}F_`!5$lLb%uR*+(zU$haBgS<J^I3Cu`&Sd#safo@;h*J7^3ur!d`HM~-#mKFQmCza2NZKUSGO#+gfso?R`sTPIkPFncq<n%wp)#&93cvkb5M&^k%+Rg=4G@13>zp4V-@<+?Gzz8MzJ(|4D>d%wMG_n!IM?%g=YnDNn8>vYLuCb#z)%O`rCT5QPryv;f{=l1uUbObfkJAZIqkLL$=;;;In{^K|H;}84Tk6q|TFLvS={@lEGc5Mvd5nP~$e1bplLmZ!7;pc;W^1u05%#&mO@=X^#dEx*bS--8#?0oz^(|>kT)WaX~eJ*L|miF5G!H0ajGUq(@d@#G$JBOZM2Cv)@H`FQdBR<?mUdS_kvHs=gpI*J8Z&r`#iSD!x4=+%^#Dx(*kOz;%gStb{lP{#bI8e9KI^8?3W5~k;@g*+QZRbMEAM)Lc4OeYj&5w!uavmPA3q6~*SUfs@zwY4!`?!C5r;Xgd?5`1zZ>SIaBR|CRwN<7cf2qHRzx$!Ken)D|s}JgyyrGBnQ#<=SUZ5VSvkQr=m*=JP&7XIpNiSa1GjUnH-|6cxKNcOZ`(_P|*2b^8-}dTz(Kh4Fr<dFP&#!X*d3m2_kK%#2U>ADv@5jFBp1s%szR4GP*19LJ<QZP<dLrrNkvJ^-ey!&Zb}js7uJtz;Z~Q#-^KnmZ>x&i->IVD}w~yNFB?Yg77xG8GSO+ioPd>m8=h$C6Qu6YJ-`vajLoeCO5I>0rern%<FSr*zzc7BeHa>8_y=2H2e8Rrsk-i8{@E1Q=f9#7xwQ>Fmd*N{YU+)md%is#0U>zPNZtw@Zg@5pJ9hbd+KY@SgN8n8R3iyPlwZE_qU&G(%;XL(@-QbkG!l(ER-ryhQP52VO;5GOGzc~+&gJ<FdACYIyYdyic)F*L34nD;W?1xvuA$o}eI0V1o3mk)!5I=!m@Jc-KhdKbi=mY1<Z{Qgmvrjz9BYwjd@B;GSAKb%l$}iZB-}DXiXkQ_p*vC0=1Mi}Tc)@qXgZRRe<XQPp-yh^3J|Uj?i{3h4I=s;b>)#j79=(Tt1RsJ&>_ZRz5q!YI%sI~ppTa-?_4|Q$67>g9fPdak)Fpip|KTO-6ns)A?4y@D;{8S618?>Bn>!D#sIxjxIQ#1MI{UbXdsVOU3HIU-{;`i<zEAnSgwGk_OZNE=gr^yKFT*#SXP>;l-*tWwIrfo94m-G?b;iNMY43eRJ=EV%uAZn5-T{1XQLkFJ;F|9#-Y<;QA^jX)qh8S$T8GcDhjGW!R<HlUJKb+~dEc|}4m^nc$fJ*a&U0?p_7N{$8YlGV{h@nju77{>pK;UgZ{E4|1$Y<!!w&96jy{0A%8^I%M7$Y^Gw~$9<PU!t@rUnX_=gccPrqaT^!yF*Z+1Q\",\"mu\":\"-823/100\",\"char\":0,\"trial_hash\":\"0517b65ce61ae9d9b4718a08ec66f5df51dd34197bbcd99ab53a2dee1fc6c51a\",\"lift_hash\":\"7c9b4ba0ddba37aa40c37d293c47d1d74f4e63f2648c66d50f8646bac5f4428a\"},\"11/20\":{\"n\":573,\"s\":\"c-oDaZ)nw37{|9=w!7Vemh)e(-O8e%S}l+$sUS+KH_;0bB3~F8^&+7pTG155v=?Pg0yC6QvIvASi-e@H6gMKRq=A+BXUv*r&9#lWxp^1toR4%q_+#EThjY$z&hzj4e4q2XqZ8p*UY7o5#Bn_CvwlwVa>-kc^ZB@bUiz#zZcm)oIm=JTj*d95iStsN=i+>p)@!t$)BXkBZ@;kXRGg1VUsW7;#`S{Y*`Rm~#<4oCkLq5>sWOh!WY>t|zBcY3kMl~!t4`<J<p*}=GyJjtRk9y{#uQKNLO*)36Tk4MyOjFne3VO1PVqK=sxtOV8F^%WQt}1iv0V2~b-!`OzVT|i59l0v`Z921yX;??@?6k*Z-%}J)kB$Z?O(a{R4TrXM|DQsqJJPGey-b!I1Z>zu%}7)R%(vD!-`+E?ynGT`(?M|?YvMoCGkX?cw$-xAJu66nEb649~5Ozt@1G-yDFuJybi_jOdOk4--F@}&ULBojR)dVo8e!*<cE}>;f(rmUYVO0M})Ht@&~&b<9JMdc1muV{3jo0r2mxobVT_w&*pS*NqNudo+0s5QRiEQw>tUhzEM#8;d6LnbKI{NpY$sK#SH#153{}}j;BkP#<TlFE`wJuC~kg_6!czjAHu%Aj6PuA&t>$hlj8634E*L)4<+GrT<;k3m48$5W?6>c`HVQ_Gx~<>sYyI&oSIj$zhAg4$d4i6_qgPXQ}9!}_+?ypZIpjQ!nyhFyl_0BJk`kWTJge!@(AvSGx()mJU=Ks?kmReap|j3e;8DMF)wUT|1cl={ZX!ZHILUS{}bwidGW9BX;ys8WS{G!sP}DA=RLwdm;3!tmQhzZ@n1=Ou{z`XXI%B-{R+i7FMslq8`k@!ETb>G&*Z1zj|!cy);q95^-X`9q4+VL)P9HF&$IMiZqhxoH1Ct&mh01czwBs|{fvk7KJq(=dg|0WV5i=JuG?mPPj%=#b=a!D+^BlYTHl;;?>zNi>TsL<859pTh^NrUzR#akyd0;j`?KzSwUoxq-`}I^6BFXig6^$TA8;S+QXbc;zqBjP#IsHL>y+Qy^j&;fBYuuVB6{$>P@%Uij|^}k_KiiMa(;LuRAl!RVf*N=zyQc`4tdK}?+!1Pr7eL0dKQMrj&BNbJ&VHm-=bXy?+zn!7tcjG&LPLSZ9nY~yj~eHGXMUtvGDc4Oivx2nXDtnI&uxO!~PpvgWua@A{c+EKbP3mG!!y?V^#2T|GR;yD$8RB8~bc>{qOxj-<z9)T<7Q4PR<u^3CMcpozQU}TN0S>yN5@Udw+aCTsMDq7?;lp%(!Ot)sy4PD}r4$U13De$E|B7_n){cbZ*YwUK1*|WqMt5{@GjF6F;yMf9;R`$8YS%ANH{yyU>qb?8Gnp8T<LfWMZ=L2rke=KEWUOA&y5@S0?#jpZvG2u1MsVzxaDkB2OGH;x?{dc_iHX$DT0m-B_03kN7Sa5B|J0KkP3#5DF7qGUq(@Y~T8Qat=M;w*7NS+)$^)kN9vOc_GjE#rj7N^d|L&zJFW7{GqGz34c((#Dx(*kOz;%gStac)2e(D2kN%?Y0$rA?m&VE;!9kp+bvgz`;q@}RlwELyQANaHzjz$F7$le5bT(F>u`b(?Bo8oUkW4lAFJ(8?4~~OkNgnN>x-do@R$1Q-uKPq{D!>)Nqtba<PANn_x2o3c!7GP&hFXMkmUJ;_@Z9Xl1t)6JrkGvc7=O3t_zN=*%3PBlZXGB9G~CtN>bl#*M<Gl%R&cSusfVv+SrxUz41U?unWETx8vZP#9r(G-{gxtyY9&=d4?BXSXr0kkvJ6Aw<i8z*Bvv%%Yu00=ee&s61ja}hP+WX;D@-an;zuhRq#Uo$QSG21^>wh_~9J;XP1p6`ND7R<@^_)tPePkei9G-bl-q4xEDUZrv1;!@ur)@ONM;GC+r)K^hI!jzxcuWYjeZPsOR4B!r{F81H25b;0e~@Vd4gVz+3nSFM~_uz!m&UKLTg&E8r8Jc7I_VzJ|Zi!+Gi*yTK`Wg-`Jtyum-_P52VO;5GOGzc~+&gJ<FdACYIyyPn`(>XSGi2cKdG_QR{-5WU0!9D-l)1&+Z<7C(Vs@Jc-KhdKbi=mY2GH}DLO*(aXl5x?OJcma9v5ANYN^9y$4H+=&=?knUI`#1+~;9c|(FZhml5MOwbJev>w{viMG3Gu{V^pbz@Mjr%k*yDTXNAMwd#6I-UAHfGa%$)O#@G1Orx!(`Glc+y<0{ruSqAux+_zy2prx)Ktu};`WFLlKGi@pcmsAJB9E9wk8u@8H(k9)Y+dd(-;i$D0sK6?2+<@*voXM``==Q|LdX5_sL-*BFN@&bRO-*W6Dj~sSzKkJO^R~|~<N7MuTmU^N-cn9#kMZLOi!8PAgyk8ipL;5+qM!ljhYaKqr9>zN#otN}qc<0xFt;zQ+yaNwnKl12fpYxnsxcF=mFUJWzzCY{Ue0Ou{|8ev8H}72f0=x_VVF&jjM;}1ma^#Ub5pPD~Ogzai`NLmE{NcM8{$a$=!gJxDp8o)C7+1~\",\"mu\":\"-33/4\",\"char\":0,\"trial_hash\":\"65a15612a5dc834386389866967badb62eea06d028a30d867b76ccc49360e8b6\",\"lift_hash\":\"053150fc7d4a5c8346a378a2348b461d8e730cbb761901a152f4f238a78a5f15\"},\"3/5\":{\"n\":573,\"s\":\"c-oDaZ)nw37{~8*ZgY2Qj?G)<5`}z`kaLojwxA?KsYp>lC=(I{eQ)Ztf`kwRUrZ_?d{IeKAc3f0O1&r|tSHRCC9A1vLRjjp-8r|r;GXjtoKODH`{wXF=Q-#3_kF(4Ik%7tzrm64tHkk29P8tHO&puzh}@v$EysR-g*Zm>k>NPr8cBZz?HeAs{f~VMque$5F%ZYgn!l!b<i^Hx>g2cm;x|p}H{&^_I4+6vCB^4_{BDfjEpa>>=NmHgJD&L89KVZ_UlG?kwQo@zuWSE&`GKA6vp@E~B>T_G?|RvVe)M+AFZ}7tr~93c5$PEaeuuSg`C;WhFFC&3C0`OAho!ex_JY5g8TB<Tj^J{f*3mOd^R*fIuTg#1D?THd&nb`fst59dzOwwTsD53qj(1LYvz{Tv;hN5`=v;r-D4({kKYpLqKJ(SE>Xq|`gpa)TwaM<1c+2@~5e}%o1@XHzqwaIk(=0oRs>e>{k33(LKNZz;PWWliIaA~J9@Tf7;zgc2RQJY1t?U|*f4#D|EV)MIISYpc@#4u0oNban*wrg}{Opq4-*GGp-^6W>`btSWSQd_2gu4der>OP&bWTCv?C%zSPs&gCjgtI=&nLyPNBirvZag-McS_20o$}R`Pxre&42yRw8GN0^w<X;dYBS`D8U4k5WkBohFYcFv!ta3YG2=4$txokcl)*oD;!XFnTZ*4?nUnr{@li#*+pqi<q~Cnoru$1taVSf!Q#dZ)fuH7!UmQ>7CrMvV2ER25$90OQ``ShELY?BUNavbgdd2gt(&N5zOL6QJZou0`#jBuroD@%1guAYc`$xa{q%1sK)H!A0*!|k)>`{Hz3x|32$FlCXW$iDDPvM`teLvi(-dra+;nVz5$hf!q+^oJgtT;4^|Fh1iWSo;FZ~unmUtW5V<9*qrIJRqjq3+L@bzeTMb1v(<DE*czYQ9Z&oK}6bi3g_2?*_?r=^n5|_dwSzxaK{zNc=z@cI$oDt9s0uhtKB7u6@!2@2t{2wpIS0&)_N6S7~1{gZI0n$LD9AyCt8-&F}99^_4pD)sW7;u0BvFdpnfJ73weZ6=&kPK>6#E->dX4ZqkUK%j3BI;ZRA>{u3Czd2^`T2R{9yIv)NoSiWidnCf`xMu-e@>_gsiJxAmI*CKz+3;No(h5bFV0yDg_I576Mi820Bj(y0n4>|T7o*OEB@Rxv~A0H2Lx%!Zycb8sH=8<C_x#L#@BQ1R{*gf~VG0FJi&c?*9DaRhHj%&UT>pOObbADYMI_9}ui>vcL9Jmqm?Fw=~FARumdO!HN{>1p|_|^V1;r>%>NY0(HCD^rNTIf)7UW&ZBKimKpP7a;z!qo}Y5j_W&1!Q%8Ff-Zr@}D7I%}cK*`^R_BPyE16{Ix&!AHT65e@5dI?Z+<kqZd2z3xE371Vm@y5nP~$e1bplLmX%Btt9zio%|min@{BUeqn8UB2OH^BlAxl33{(g3^%#meL)ZSBfd4qg4{D3g5Hhw;id{M`DQ=%9Qv&@*@vEE=O)}1H`FQdBR-r*UdS_kG2iofIG=h$-?qu&2K4)zLkWLSzr=+RKadBH#Dls+&&<8Ik~mPe>(+(yr_ZP)yhD763w3+EJD<pZy*=P_^45Q=-<J-YO7MVP=*e}5yl$G&D0~F_IRA;8L7ejkx3(sBQy=(8eu(G1Wi1H~sK5S0Plx-)tF5=Kd-8@J<~Q~>B)mX9QfGw?<s{E5&s?Z}|22?H;zd0Zm)WyIzCQan*m?8qa8uuTbxQU7qeu57_5IF@(4mj440%8BN$|ICc}G(B#shJ|F7)Exjpp9OUhDwh<cmDJ?#U~8h8IUpok(y(9BOxMO#H#F>CXo{h&O(|cTZO$SF<_fhq?hj#I5(>?4+-N7xG8Gm<KQTPd>m8`&j?-t$UL=;Wy{9f8>pDGsI8gfuHUh@CE0>=dXWzf57Wg;U+`A;1kx3NBSZ-!C(Af{)@TcX0*B^+;G_czk5jJWpD*gFb@wCH~0hI8tvbam%$}+;0pewAAvLX74Qj9yT33GU&G(%VL$bb-QbkG!l(ER-ryheCVYus@EZJp-|UCS!836hy|=|Yv)}au?^2({0Xg^-JFp*K1&8P*4&V^{f-i6kPO|t3{DN2Fi9gf<_(dN$H@|^raLhXKB#-zFU%(5<gMV-jznNdK8^7rr=y6{mpV-Gfa0Bn6hj_tv#Dn<4ljPZa==%rxhfjzn{-T%sgE#shc*7o_LqCEK!6WvehyDmY;9<Vm&j_EwKX?0n;GRVN!4u%0`xA9ZUmW#6@)C6lKB*Jd(Muh1|Dx}KH|m)E;EFoKPVB>8?Bg8HwO;cH_Tmrzv5sEer@SxWb4K`b^t~G2f$%gV_htBo{j8H0_#6F}V;y<qu!HkQ?|pHc_(<RZ>X~|=-%?N12loKpThy!T7F_e5;{L)&9n#O?HR=_8S@ZB2_Astpy)WS*c;~V9Rmpo6-hl_PA9?h#&VKfFd@~`5m*a#UpPzN^LrcOxAjHk@Z|=GD1$Y<!!w$|xjy{0A<;Wv>BHoO|nRt?4@`t~S_`|yx{$a$=i9ao?j{gB_`7Ue\",\"mu\":\"-167/20\",\"char\":0,\"trial_hash\":\"5310edb4f6cb21ce95f7b928564d611aec6e358163fb34b9c3c9da43f0bc3c2e\",\"lift_hash\":\"d275e82abbb2a9bc2d0d2899ea5e4df5a44569dad420496132c2ebeb4c742395\"}}")
for J in map(F,[".4",".48",".5",".52",".55",".6"]):
 den=J.denominator;num=J.numerator;K=(K1*den+K2*num).tocsr();scale=4*den
 record=W[str(J)];char=record["char"];V,gd=blocks[char]
 r0,r1=np.frombuffer(zlib.decompress(base64.b85decode(record["s"])),dtype="<i8").reshape(2,record["n"])
 assert V.shape[1]==record["n"]
 mu=F(record["mu"]);muint=int(mu*scale);assert mu*scale==muint
 q0=V@r0;d0=dot(q0,q0);assert d0>0
 assert hashlib.sha256(q0.astype("<i8").tobytes()).hexdigest()==record["lift_hash"]
 margins=[]
 for c,(T,g,A,B)in enumerate(small):
  C=A*den+B*num-np.diag(g*muint)
  if c==char:
   t=g*r0
   # exact integer congruence scaled 2^24.
   assert int(np.max(abs(C)))*2**24+2*scale*int(np.max(abs(t)))**2<2**62
   C=C*2**24+2*scale*np.outer(t,t)
  m,S=gram(C);margins.append((m,S))
 # H+rank1 >= mu on Sz=0, so lambda2>=mu by variational min-max.
 q=V@r1;D0=dot(q,q)
 assert hashlib.sha256(q.astype('<i8').tobytes()).hexdigest()==record['trial_hash']
 assert D0>0 and all(int(x)==0 or s.bit_count()==8 for s,x in zip(map(int,ss),q))
 Kq=K@q;nrg=dot(q,Kq);Eq=F(nrg,scale*D0);assert Eq<mu
 R=sum((int(x)*D0-int(y)*nrg)**2for x,y in zip(Kq,q))
 res2=F(R,scale*scale*D0**3)
 trace=ceil_sqrt(res2/(mu-Eq)**2);assert trace<1
 values=[]
 for k,O in enumerate(ops):
  Oq=O@q
  if k in (3,4):x=F(dot(Oq,Oq),16*N*N*D0);radius=F(9,16)*trace
  else:x=F(dot(q,Oq),4*N*N*D0);radius=F(5,16)*trace
  low=max(F(0),dec_lower(x-radius));up=dec_upper(x+radius)
  values.append(dict(lo=str(low),hi=str(up),rayleigh=str(x)))
 assert F(values[-1]["hi"])<F(2,N*N) # all ground multiplets have integer total spin, cert singlet.
 out=dict(J=str(J),n=16,mu=str(mu),Etrial=str(Eq),gap_to_second_at_least=str(mu-Eq),norm=D0,residual2=str(res2),trace=str(trace),char=char,q0norm=d0,gram_min=min(m for m,s in margins),block_margins=margins,obs=values,trial_hash=hashlib.sha256(q.astype("<i8").tobytes()).hexdigest(),lift_hash=hashlib.sha256(q0.astype("<i8").tobytes()).hexdigest())
 print("CERT",json.dumps(out),flush=True)
 print("DECIMAL",float(J),[tuple(float(F(a[k]))for k in ("lo","hi"))for a in values],flush=True)

