// Exact support-weighted closed-return root bound (Node.js)
'use strict';
const fs=require('fs'),data=JSON.parse(fs.readFileSync(process.argv[2]||'counts.json','utf8')),raw=data.kernels,D=data.low;
const bnum=50000n,bden=49999n,B=12,limit=144,zero=256*512+256;
let bn=[1n],bd=[1n];for(let i=1;i<=12;i++){bn.push(bn.at(-1)*bnum);bd.push(bd.at(-1)*bden);}
let kern={};for(let [ls,z]of Object.entries(raw)){let l=Number(ls),a=new Map();
 for(let[k,v]of z.entries){let[x,y,d]=k.split(',').map(Number);if(!Number.isSafeInteger(v)||d<0||d>l||Math.abs(x)+Math.abs(y)>l)throw Error('invalid kernel');
  let p=zero+x*512+y,w=BigInt(v)*bn[d]*bd[l-d],q=a.get(p);if(!q){q=[0n,0n];a.set(p,q);}q[0]+=w;q[1]+=w*BigInt(d);}
 kern[l]={K:a,den:BigInt(z.den)*bd[l]};}
kern[0]={K:new Map([[zero,[1n,0n]]]),den:1n};
function conv(a,b){let o=new Map();for(let[k,v]of a)for(let[l,w]of b){let p=k+l-zero,z=o.get(p);if(!z){z=[0n,0n];o.set(p,z);}z[0]+=v[0]*w[0];z[1]+=v[1]*w[0]+v[0]*w[1];}return o;}
function sum(a){let w=0n,m=0n;for(let v of a.values()){w+=v[0];m+=v[1];}return [w,m];}
let out={ret:{},masses:{},stem:[]};
for(let l=0;l<=B;l+=2){let [w,m]=sum(kern[l].K),den=kern[l].den;out.masses[l]=[w.toString(),m.toString(),den.toString()];}
let P=kern[0].K,denP=1n,zeroP=[1n,0n],zeroB=kern[B].K.get(zero);
for(let q=0;q<limit/B;q++){
 for(let r=0;r<B;r+=2){let m=q*B+r;if(m<16)continue;let W=0n,M=0n;for(let[k,w]of kern[r].K){let v=P.get(2*zero-k);if(v){W+=v[0]*w[0];M+=v[1]*w[0]+v[0]*w[1];}}
  let zr=kern[r].K.get(zero),W0=zeroP[0]*zr[0],M0=zeroP[1]*zr[0]+zeroP[0]*zr[1];
  if(W<W0||M<M0)throw Error('return mismatch');
  let n=M*bden+(bnum-bden)*M0-W*bden+W0*bden,den=denP*kern[r].den*bden;
  if(n<=0n)throw Error('nonpositive closed return');out.ret[m]=[n.toString(),den.toString()];}
 if(q+1<limit/B){P=conv(P,kern[B].K);denP*=kern[B].den;zeroP=[zeroP[0]*zeroB[0],zeroP[1]*zeroB[0]+zeroP[0]*zeroB[1]];
  if(P.size!==(B*(q+1)+1)**2)throw Error('support extent');out.stem.push([q+1,P.size]);}}
const C=out;
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t;}return a;}
function F(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}if(!b)throw Error('zero denominator');let g=gcd(a,b);return [a/g,b/g];}
const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),sub=(a,b)=>add(a,F(-b[0],b[1])),pow=(a,k)=>F(a[0]**BigInt(k),a[1]**BigInt(k));
const one=F(1),b=F(bnum,bden),norm=F(1414214,1000000);
if(norm[0]**2n<2n*norm[1]**2n)throw Error('norm underbound');
const mss=Object.fromEntries(Object.entries(C.masses).map(([r,[w,m,d]])=>[r,[F(w,d),F(m,d)]]));
function bound(T){
 let s=div(norm,T),A=F(0);
 for(let m of [2,4,6,8,10,12,14])for(let [n,w]of D[m].byN)
  A=add(A,mul(mul(mul(F(w,D[m].den),pow(s,m)),pow(b,n)),F(n-1,m===2?4:1)));
 let low=A;
 for(let m=16;m<144;m+=2)A=add(A,mul(F(...C.ret[m]),pow(s,m)));
 let closed=sub(A,low);
 let [kw,km]=mss[12],X=mul(kw,pow(s,12)),den=sub(one,X);if(den[0]<=0n)throw Error('tail convergence');
 let tail=F(0),Q=12;
 for(let r=0;r<12;r+=2){let [rw,rm]=mss[r];let mrat=div(km,kw),a=mul(mul(mrat,rw),add(div(F(Q),den),div(X,pow(den,2)))),c=div(rm,den),t=mul(mul(b,pow(s,r)),mul(pow(X,Q),add(a,c)));tail=add(tail,t);}
 A=add(A,tail);
 let p=mul(F(4),mul(b,s)),u=pow(p,2),denp=sub(one,u);
 if(denp[0]<=0n)throw Error('all-walk moments diverge');
 let M1=div(mul(F(2),u),pow(denp,2)),M2=div(mul(mul(F(4),u),add(one,u)),pow(denp,3));
 let out={T:T.map(String),A:A.map(String),low:low.map(String),closed:closed.map(String),tail:tail.map(String),X:X.map(String),p:p.map(String),M1:M1.map(String),M2:M2.map(String)};
 if(A[0]<A[1]){let B1=div(mul(F(2),M1),sub(one,A)),B2=div(add(add(mul(F(6),M2),mul(mul(F(4),B1),M2)),add(mul(pow(B1,2),M2),pow(B1,2))),sub(one,A));out.B1=B1.map(String);out.C=add(B2,one).map(String);}
 return out;
}
let rows=[F(599,100),F(6),F(601,100),F(32,5)].map(bound);
if(BigInt(rows[0].A[0])<=BigInt(rows[0].A[1])||BigInt(rows[1].A[0])>=BigInt(rows[1].A[1]))throw Error('strict and nonwin changed');
console.log(JSON.stringify(rows));
