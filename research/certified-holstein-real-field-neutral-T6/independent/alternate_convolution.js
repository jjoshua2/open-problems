'use strict';
const assert=require('assert'),crypto=require('crypto'),input=JSON.parse(process.argv[1]);
const B=12,offset=512,base=1024,O=offset*base+offset,bn=50000n,bd=49999n;
const pos=(x,y)=>O+x*base+y;
function addMap(m,k,v){m.set(k,(m.get(k)||0n)+v)}
function conv(a,b){let m=new Map();for(const [p,x]of a)for(const [q,y]of b)addMap(m,p+q-O,x*y);return m}
function dot(a,b){let x=0n;for(const[k,v]of b)x+=(a.get(2*O-k)||0n)*v;return x}
function sum(m){let z=0n;for(const x of m.values())z+=x;return z}
const K={0:new Map([[O,1n]])},J={0:new Map([[O,0n]])},den={0:1n};
for(const [ls,k]of Object.entries(input.kernels)){
 const l=Number(ls);K[l]=new Map();J[l]=new Map();den[l]=BigInt(k.den)*bd**BigInt(l);
 for(const [s,v]of k.entries){
  const [x,y,d]=s.split(',').map(Number),z=BigInt(v)*bn**BigInt(d)*bd**BigInt(l-d);
  assert(d>=0&&d<=l&&Math.abs(x)+Math.abs(y)<=l);
  addMap(K[l],pos(x,y),z);addMap(J[l],pos(x,y),z*BigInt(d));
 }
}
const JK={};for(let r=0;r<B;r+=2)JK[r]=conv(J[B],K[r]);
const powers=[K[0]],ret={};
for(let q=1;q<12;q++){
 powers[q]=conv(powers[q-1],K[B]);assert(powers[q].size===(q*B+1)**2);
 for(let r=0;r<B;r+=2){
  const m=q*B+r;if(m<16)continue;
  const W=dot(powers[q],K[r]),M=BigInt(q)*dot(powers[q-1],JK[r])+dot(powers[q],J[r]);
  const z=K[B].get(O),w0=z**BigInt(q)*K[r].get(O),m0=BigInt(q)*J[B].get(O)*z**BigInt(q-1)*K[r].get(O)+z**BigInt(q)*J[r].get(O);
  const W1=W-w0,M1=M-m0;assert(W1>=0n&&M1>=W1);
  ret[m]=[bd*(M1-W1)+bn*m0,bd*den[B]**BigInt(q)*den[r]];
 }
}
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a}
function F(a,b=1n){a=BigInt(a);b=BigInt(b);assert(b!==0n);if(b<0n){a=-a;b=-b}const g=gcd(a,b);return[a/g,b/g]}
const plus=(a,b)=>F(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),times=(a,b)=>F(a[0]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]],minus=(a,b)=>plus(a,neg(b)),over=(a,b)=>F(a[0]*b[1],a[1]*b[0]),pow=(a,k)=>F(a[0]**BigInt(k),a[1]**BigInt(k));
const one=F(1),b=F(bn,bd),norm=F(1414214,1000000);
function bound(T){
 const s=over(norm,T);
 let lo=F(0),closed=F(0),tail=F(0);
 for(const [m,z]of Object.entries(input.low))for(const [n,x]of z.byN){
  const item=times(times(F(x,z.den),pow(s,+m)),times(pow(b,n),F(n-1,+m===2?4:1)));
  lo=plus(lo,item)
 }
 for(const[m,z]of Object.entries(ret))closed=plus(closed,times(F(...z),pow(s,+m)))
 const KB=F(sum(K[B]),den[B]),JB=F(sum(J[B]),den[B]),X=times(KB,pow(s,B)),D=minus(one,X);assert(D[0]>0n);
 // Sum_{q≥12} q X^q = X^12(12−11X)/(1−X)^2.
 const Sq=over(times(pow(X,12),minus(F(12),times(F(11),X))),pow(D,2)),S=over(pow(X,12),D)
 for(let r=0;r<B;r+=2){
  const Kr=F(sum(K[r]),den[r]),Jr=F(sum(J[r]),den[r]);
  tail=plus(tail,times(times(b,pow(s,r)),plus(times(times(Kr,over(JB,KB)),Sq),times(Jr,S))))
 }
 const A=plus(plus(lo,closed),tail),p=times(F(4),times(b,s)),u=pow(p,2),dd=minus(one,u);assert(dd[0]>0n)
 const M1=over(times(F(2),u),pow(dd,2)),M2=over(times(F(4),times(u,plus(one,u))),pow(dd,3))
 let out={T:T.map(String),A:A.map(String),low:lo.map(String),closed:closed.map(String),tail:tail.map(String),X:X.map(String),p:p.map(String),M1:M1.map(String),M2:M2.map(String)};
 if(A[0]<A[1]){
  const B1=over(times(F(2),M1),minus(one,A)),B2=over(plus(times(M2,plus(plus(F(6),times(F(4),B1)),pow(B1,2))),pow(B1,2)),minus(one,A));
  out.B1=B1.map(String);out.C=plus(B2,one).map(String)
 }
 return out;
}
const rows=[F(599,100),F(6),F(601,100),F(32,5)].map(bound);
const digest=crypto.createHash('sha256').update(JSON.stringify(rows)+'\n').digest('hex');
assert.equal(digest,'f16fbf361a110f78952f01402936a4a62bd40ffdb4ca402091805275b47f2692');
console.log('PASS all independent scalar-convolution, derivative multiplicity, zero/nonzero closure, tail and exact row digest',digest,'return orders',Object.keys(ret).length);
