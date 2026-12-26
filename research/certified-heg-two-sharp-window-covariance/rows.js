function crossRows(s,src,old2,ep2,old3,ratio2,ratio3,sharp2,sharp3){
let S3={base:build(old,[]),extended:build(old,half)},out=[],Gsize=BigInt(ratio2.grid.lensSize),Mangle=BigInt(ratio2.grid.angles),scale=BigInt(ratio2.grid.scale),Ltable=ratio2.grid.lens.map(BigInt),sinlo=ratio2.grid.sinlo.map(P);
function isqrt(n){if(n<0n)throw Error('sqrt');if(n<2n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
function dist0(a,l,r){return cmp(a,l)<0n?S(l,a):cmp(a,r)>0n?S(a,r):q(0)}
function lens2ByT2(t){if(cmp(t,q(1))>=0n)return 0n;let i=isqrt(t[0]*Gsize*Gsize/t[1]);return Ltable[Number(i)]}
function upper2(R,a,l,r,avg){let m=dist0(a,l,r),den=pow(M(q(2),R),2),d0=D(pow(m,2),den);if(!avg)return M(pow(R,2),q(lens2ByT2(d0),scale));let cross=D(M(q(4),M(a,l)),den),v=0n;for(let x of sinlo)v+=lens2ByT2(A(d0,M(cross,x)));return M(pow(R,2),q(v,Mangle*scale))}
function lens3(R,t){if(cmp(t,M(q(2),R))>=0n)return q(0);return D(M(A(M(q(4),R),t),pow(S(M(q(2),R),t),2)),q(16))}
function I3(R,t){return A(S(M(q(1,2),M(pow(R,3),pow(t,2))),M(q(1,4),M(pow(R,2),pow(t,3)))),D(pow(t,5),q(80)))}
function upper3(R,a,l,r,avg){let m=dist0(a,l,r);if(cmp(m,M(q(2),R))>=0n)return q(0);if(!avg)return lens3(R,m);if(l[0]<=0n)return pow(R,3);return min(pow(R,3),D(S(I3(R,M(q(2),R)),I3(R,m)),M(q(2),M(a,l))))}
function minNull(a,b){return a===null?b:b===null?a:min(a,b)}
function p2or6(dim,geo,Nsite){if(dim===2)return geo==="square"?M(pi[0],q(Nsite)):D(M(pi[0],q(2*Nsite)),sqrtI(q(3))[1]);let f=geo==="sc"?q(16,9):geo==="bcc"?q(3):q(32,9);return M(M(f,pow(pi[0],2)),q(Nsite*Nsite))}
let Kcache=new Map;
for(let row of s.cases){let Nsite=src.find(x=>x.id===row.id).n,geo=src.find(x=>x.id===row.id).lattice,dim=row.dim,c=P(row.c),p=p2or6(dim,geo,Nsite),power=dim===2?2:6,oldCaps=[],z3=dim===3?S3[row.shape]:null,rho=dim===3?P(row.scale):null,h=dim===3?D(rho,q(8)):null,C3=dim===3?A(D(z3.g0,rho),M(q(3,4),M(pow(rho,2),z3.m2))):null,B3=dim===3?M(q(2),S(C3,c)):null;
if(dim===2){let x=old2.finite.find(x=>x.id===row.id);if(!x)throw Error('prior');oldCaps=x.caps.map(x=>({b:P(x.b),cap:P(x.cap)}))}else{let x=old3.rows.find(x=>x.id===row.id);if(!x||x.c!==row.c)throw Error('prior');oldCaps=x.real.map(x=>({b:P(x.b),cap:P(x.cap)}))}
let direct2=dim===2?ep2.direct.map(x=>({...x,B:M(q(2),S(P(x.C),c))})):null;
function near(b){let cap=q(Nsite-1);for(let x of oldCaps)if(cmp(x.b,b)>=0n)cap=min(cap,x.cap);if(dim===2){for(let w of direct2){let next=w.cuts.find(x=>cmp(P(x.b),b)>=0n);if(next)cap=min(cap,D(M(w.B,b),P(next.G)))}}else{let t=D(b,h);if(cmp(t,z3.contacts[0])<0n){let U=D(M(q(2),z3.H(t)),b);if(U[0]>0n)cap=min(cap,D(B3,U))}}return cap}
for(let rr of s.R)for(let aa of s.aOverR){let R=P(rr),a=M(R,P(aa)),lo=S(a,M(q(2),R)),hi=A(a,M(q(2),R)),mu=pow(R,dim),mu2=pow(mu,2),iid=M(mu2,S(q(1),q(1,Nsite))),geom=cmp(p,pow(M(q(2),hi),power))>0n;
if(!geom){out.push({id:row.id,dim,geo,N:Nsite,R:rr,aOverR:aa,mu:str(mu),geometry:false,reason:"unique-image geometry nontransfer"});continue}
let opts=[];if(dim===2){for(let x of ratio2.ratios.filter(z=>z.R===rr&&z.aOverR===aa&&z.lam)){let B=direct2.find(z=>z.shape===x.shape).B;opts.push({shape:x.shape,lam:x.lam,B:str(B),cap:str(M(P(x.lam),B))})}}else{let x=ratio3.find(z=>z.shape===row.shape&&z.scale===row.scale&&z.R===rr&&z.aOverR===aa);if(x?.lam){if(x.C!==str(C3))throw Error('cost');opts.push({shape:x.shape,scale:x.scale,lam:x.lam,B:str(B3),cap:str(M(P(x.lam),B3))})}}
let ratio=opts.reduce((a,b)=>a===null||cmp(P(b.cap),P(a.cap))<0n?b:a,null),key=dim+":"+rr+":"+aa;
let geomData=Kcache.get(key);
if(!geomData){let cuts=[...oldCaps.map(x=>x.b),...(dim===2?ep2.allCuts.map(P):["5/4","3/2","7/4","2","9/4","5/2","3"].map(P)),lo,hi].filter(x=>x[0]>0n&&cmp(x,hi)<=0n).sort((a,b)=>cmp(a,b)<0n?-1:cmp(a,b)>0n?1:0).filter((x,i,a)=>!i||cmp(x,a[i-1])!==0n);
let prev=q(0),ks=[];for(let b of cuts){let [L,U]=[max(prev,lo),min(b,hi)],av=q(0),no=q(0);if(cmp(L,U)<0n){av=dim===2?upper2(R,a,L,U,true):upper3(R,a,L,U,true);no=dim===2?upper2(R,a,L,U,false):upper3(R,a,L,U,false)}ks.push({b,av,no});prev=b}
let av=q(0),no=q(0);for(let i=ks.length-1;i>=0;i--){av=max(av,ks[i].av);no=max(no,ks[i].no);ks[i].avM=av;ks[i].noM=no}geomData=ks;Kcache.set(key,ks)}
let layer=q(0),unaveraged=q(0),layerRows=[];for(let i=0;i<geomData.length;i++){let x=geomData[i],m=near(x.b),w=S(x.avM,geomData[i+1]?.avM||q(0)),wn=S(x.noM,geomData[i+1]?.noM||q(0));layer=A(layer,M(w,m));unaveraged=A(unaveraged,M(wn,m));layerRows.push({b:str(x.b),M:str(m),Kmax:str(x.avM),W:str(w),unaveragedW:str(wn)})}
let encl=A(R,D(a,q(2))),sharp=dim===2?sharp2:sharp3,matches=sharp.filter(x=>x.id===row.id&&cmp(P(x.R),encl)>=0n&&x.best.F!==null).sort((a,b)=>cmp(P(a.R),P(b.R))<0n?-1:1),enc=matches.length?D(P(matches[0].best.F),q(2)):null;
let oldCap=min(min(layer,unaveraged),M(mu,q(Nsite-1)));oldCap=minNull(oldCap,enc);let cap=minNull(oldCap,ratio?P(ratio.cap):null);let cov=S(cap,mu2),iidCov=N(D(mu2,q(Nsite)));out.push({id:row.id,dim,geo,N:Nsite,R:rr,aOverR:aa,mu:str(mu),geometry:true,ratio,opts,oldLayer:str(layer),unaveraged:str(unaveraged),enclosing:enc===null?null:{R:matches[0].R,cap:str(enc),dependency:dim===2?"prospective planar sharp-count":"audited 3D sharp-count"},oldCap:str(oldCap),cap:str(cap),covUpper:str(cov),iidCov:str(iidCov),negative:cov[0]<0n,belowIid:cmp(cov,iidCov)<0n,oldNegative:cmp(oldCap,mu2)<0n,oldBelowIid:cmp(oldCap,iid)<0n,strict:ratio!==null&&cmp(P(ratio.cap),oldCap)<0n,layerRows})
}}
return out;
}