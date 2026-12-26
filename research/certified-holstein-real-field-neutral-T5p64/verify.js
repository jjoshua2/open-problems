// Exact defect-root boundary block contraction. Input count data JSON.
'use strict';
const fs=require('fs'),data=JSON.parse(fs.readFileSync(process.argv[2]||'counts.json','utf8')),B=12,limit=144,zero=256*512+256,bnum=50000n,bden=49999n;
let bn=[1n],bd=[1n];for(let i=1;i<=B;i++){bn.push(bn.at(-1)*bnum);bd.push(bd.at(-1)*bden);}
let kern={};
for(let[ls,z]of Object.entries(data.kernels)){let l=Number(ls),res={den:BigInt(z.den)*bd[l]};for(let key of ['all','first','last']){let a=new Map();for(let[k,v]of z[key]){let[x,y,d]=k.split(',').map(Number);if(!Number.isSafeInteger(v)||d<0||d>l||Math.abs(x)+Math.abs(y)>l)throw Error('invalid kernel');let p=zero+x*512+y,w=BigInt(v)*bn[d]*bd[l-d],q=a.get(p);if(!q){q=[0n,0n];a.set(p,q)}q[0]+=w;q[1]+=w*BigInt(d);}res[key]=a;}kern[l]=res;}
kern[0]={den:1n,all:new Map([[zero,[1n,0n]]]),first:new Map([[zero,[1n,0n]]]),last:new Map([[zero,[1n,0n]]])};
function conv(a,b){let o=new Map();for(let[k,v]of a)for(let[l,w]of b){let p=k+l-zero,z=o.get(p);if(!z){z=[0n,0n];o.set(p,z);}z[0]+=v[0]*w[0];z[1]+=v[1]*w[0]+v[0]*w[1];}return o;}
function prod(v,w){return[v[0]*w[0],v[1]*w[0]+v[0]*w[1]];}
function ret(a,b){let W=0n,M=0n;for(let[k,v]of a){let w=b.get(2*zero-k);if(w){W+=v[0]*w[0];M+=v[0]*w[1]+v[1]*w[0];}}return[W,M];}
function mass(a){let w=0n,m=0n;for(let v of a.values()){w+=v[0];m+=v[1];}return[w,m];}
const R={},massTab={};
for(let l=0;l<=B;l+=2){let k=kern[l];massTab[l]=Object.fromEntries(['all','first','last'].map(t=>[t,[...mass(k[t]),k.den].map(String)]));}
let P=kern[B].first,denP=kern[B].den,zeroP=P.get(zero),U=kern[B].all,U0=U.get(zero);
function add(m,l){let [W,M]=ret(P,kern[l].last),[W0,M0]=prod(zeroP,kern[l].last.get(zero));if(W<W0||M<M0)throw Error('return mismatch');let n=M*bden+(bnum-bden)*M0-W*bden+W0*bden,den=denP*kern[l].den*bden;if(n<=0n)throw Error('nonpositive support return');R[m]=[String(n),String(den)];}
for(let q=1;q<limit/B;q++){
  for(let r=2;r<B;r+=2){let m=q*B+r;if(m>=16)add(m,r);}
  if(q+1<limit/B){add((q+1)*B,B);P=conv(P,U);denP*=kern[B].den;zeroP=prod(zeroP,U0);}
}
if(Object.keys(R).length!==64)throw Error('missing returns');
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t;}return a;}
function F(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}if(!b)throw Error('zero denominator');let g=gcd(a,b);return[a/g,b/g];}
const addF=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),sub=(a,b)=>addF(a,F(-b[0],b[1])),pow=(a,k)=>F(a[0]**BigInt(k),a[1]**BigInt(k));
const one=F(1),b=F(bnum,bden),norm=F(1414214,1000000);if(norm[0]**2n<2n*norm[1]**2n)throw Error('norm');
const ms={};for(let[l,x]of Object.entries(massTab)){ms[l]={};for(let[t,[w,m,d]]of Object.entries(x))ms[l][t]=[F(w,d),F(m,d)];}
for(let[m,v]of Object.entries(data.low)){let a=new Map();for(let[nk,w]of v.byNK){let[n,k]=nk.split(',').map(Number);if(k<1||k>4)throw Error('bad root degree');a.set(n,(a.get(n)||0n)+BigInt(w));}for(let[n,w]of v.byN)if(a.get(n)!==BigInt(w))throw Error('root degree histogram mismatch');}
function bound(T){
 let s=div(norm,T),low=F(0),mid=F(0);
 for(let[m,z]of Object.entries(data.low))for(let[nk,w]of z.byNK){let[n,k]=nk.split(',').map(Number);low=addF(low,mul(mul(mul(F(w,z.den),pow(s,Number(m))),pow(b,n)),F((n-1)*(4-k),4*(m==2?4:1))));}
 for(let[m,z]of Object.entries(R))mid=addF(mid,mul(F(...z),pow(s,Number(m))));
 let[K,J]=ms[B].all,[Fw,Fm]=ms[B].first,X=mul(K,pow(s,B)),d=sub(one,X);if(d[0]<=0n)throw Error('nonconvergent tail');
 let Q=limit/B,tail=F(0),M1=F(0),M2=F(0);
 for(let r=0;r<B;r+=2){let [Lw,Lm]=ms[r||B].last,c=r?1:2,C=div(mul(Fw,Lw),pow(K,c)),dx=div(X,pow(d,2)),qseries=addF(div(F(Q-c),d),dx),a=addF(div(addF(div(Fm,Fw),div(Lm,Lw)),d),mul(div(J,K),qseries));
 tail=addF(tail,mul(mul(mul(mul(b,pow(s,r)),pow(X,Q)),C),a));
 // Full-root moments: n^j <=m^j, b^n<=b^(1+D), no return/no boundary restriction needed. m=0 contributes zero.
 let [Kw]=ms[r].all,f=mul(mul(b,pow(s,r)),Kw);
 let mi=addF(mul(F(B),dx),div(F(r),d));
 let mi2=addF(addF(mul(F(B*B),div(mul(X,addF(one,X)),pow(d,3))),mul(F(2*B*r),dx)),div(F(r*r),d));
 M1=addF(M1,mul(f,mi));M2=addF(M2,mul(f,mi2));}
 let A=addF(addF(low,mid),tail),out={T:T.map(String),A3:A.map(String),low:low.map(String),mid:mid.map(String),tail:tail.map(String),X:X.map(String),M1:M1.map(String),M2:M2.map(String)};
 if(A[0]<A[1]){let B1=div(mul(F(2),M1),sub(one,A)),D2=addF(addF(mul(F(6),M2),mul(mul(F(4),B1),M2)),mul(pow(B1,2),M2)),B2=div(addF(D2,pow(B1,2)),sub(one,A));let full1=addF(mul(F(2),M1),mul(M1,B1)),full2=addF(addF(D2,mul(M1,B2)),pow(full1,2));out.B1=B1.map(String);out.B2=B2.map(String);out.C=addF(one,full2).map(String);}
 return out;
}
let rows=[F(56,10),F(563,100),F(564,100),F(565,100),F(57,10),F(6)].map(bound);
if(BigInt(rows[1].A3[0])<=BigInt(rows[1].A3[1])||BigInt(rows[2].A3[0])>=BigInt(rows[2].A3[1]))throw Error('threshold changed');
console.log(JSON.stringify(rows));
