'use strict';
const {counts,rows}=JSON.parse(require('fs').readFileSync(0,'utf8'));
const G=(a,b)=>{while(b){let r=a%b;a=b;b=r;}return a<0n?-a:a};
const f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=G(a,b);return [a/g,b/g]};
const plus=(a,b)=>f(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]],minus=(a,b)=>plus(a,neg(b)),times=(a,b)=>f(a[0]*b[0],a[1]*b[1]),over=(a,b)=>f(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>f(a[0]**BigInt(n),a[1]**BigInt(n)),eq=(a,b)=>a[0]*b[1]===a[1]*b[0],F0=f(0),F1=f(1),B=12,b=f(50000,49999);
const mul=(...args)=>args.reduce(times,F1),sum=(...args)=>args.reduce(plus,F0);
const M={0:{all:[F1,F0]}};
for(let [l,k] of Object.entries(counts.kernels)){
 M[l]={};for(let type of ['all','first','last']){
 let w=F0,m=F0;for(let [key,z] of k[type]){let d=Number(key.split(',')[2]);let x=mul(f(z,k.den),pow(b,d));w=plus(w,x);m=plus(m,mul(f(d),x));}M[l][type]=[w,m];}}
for(let row of rows){
 let T=f(...row.T),s=over(f(1414214,1000000),T),low=F0;for(let [l,k]of Object.entries(counts.low))for(let [nk,z]of k.byNK){let [n,j]=nk.split(',').map(Number);low=plus(low,mul(f(z,k.den),pow(s,Number(l)),pow(b,n),f((n-1)*(4-j),4*(l==='2'?4:1))));}
 let [K,J]=M[B].all,[Fw,Fm]=M[B].first,X=mul(K,pow(s,B)),D=minus(F1,X);
 let S0=over(F1,D),S1=over(X,pow(D,2)),S2=plus(S1,over(mul(f(2),pow(X,2)),pow(D,3)));
 let Q=12,tail=F0,m1=F0,m2=F0;
 for(let r=0;r<B;r+=2){
  let c=r?1:2,[Lw,Lm]=M[r||B].last;
  // Shift q=Q+j. For moment, differentiate product of q-c middle blocks directly.
  let p0=mul(Fw,Lw,pow(K,Q-c)),p1=plus(mul(plus(mul(Fm,Lw),mul(Fw,Lm)),pow(K,Q-c)),mul(f(Q-c),Fw,Lw,J,pow(K,Q-c-1)));
  let tail0=mul(p1,S0),tail1=mul(p0,over(J,K),S1);
  tail=plus(tail,mul(b,pow(s,B*Q+r),plus(tail0,tail1)));
  let pref=mul(b,pow(s,r),M[r].all[0]);m1=plus(m1,mul(pref,plus(mul(f(B),S1),mul(f(r),S0))));m2=plus(m2,mul(pref,sum(mul(f(B*B),S2),mul(f(2*B*r),S1),mul(f(r*r),S0))));
 }
 for(let [key,v]of [['low',low],['tail',tail],['X',X],['M1',m1],['M2',m2],['A3',sum(low,tail,f(...row.mid))]])if(!eq(v,f(...row[key])))throw Error(key+' at '+row.T);
 if(row.C){let A=f(...row.A3),B1=over(mul(f(2),m1),minus(F1,A)),D2=mul(m2,sum(f(6),mul(f(4),B1),pow(B1,2))),B2=over(plus(D2,pow(B1,2)),minus(F1,A)),F1full=mul(m1,plus(f(2),B1)),C=sum(F1,D2,mul(m1,B2),pow(F1full,2));for(let [key,v]of [['B1',B1],['B2',B2],['C',C]])if(!eq(v,f(...row[key])))throw Error(key);}
 console.log(row.T.join('/')+' independent shift-q tail/moments/derivative PASS');
}
