// Node.js. The floating proposal is not used as evidence; exact verification is mandatory.
"use strict";

function rows(n){const S=[];function f(a,k,N){if(k===8){S.push([...a,N]);return}for(let i=0;i<=N;i++)f([...a,i],k+1,N-i)}f([],0,n);return S;}
const E=[];for(let r=0;r<3;r++)for(let c=0;c<3;c++)for(const [dr,dc] of [[1,0],[0,1]])if(r+dr<3&&c+dc<3)E.push([3*r+c,3*(r+dr)+c+dc]);const W=[2,3,2,3,4,3,2,3,2];
const pow=Array.from({length:9},(_,i)=>32**i);const key=s=>s.reduce((a,x,i)=>a+x*pow[i],0);
function solve(n,U,mu,b,max=480){
 const S=rows(n), L=S.length,M=new Map(S.map((s,i)=>[key(s),i])), T=new Uint32Array(L+1), J=new Uint32Array(24*L),C=new Float64Array(24*L),D=new Float64Array(L),F=new Float64Array(L);let used=0;
 for(let i=0;i<L;i++){const s=S[i],k=key(s); D[i]=U*s.reduce((a,x,j)=>a+W[j]*x*(x-1)/48,0)-mu*(n-9)-b;if(D[i]<=0)return {fail:"diag",d:D[i]};
 for(const e of E)for(let flip=0;flip<2;flip++){const p=e[flip],q=e[1-flip];if(s[q]){const to=M.get(k+pow[p]-pow[q]);if(to===undefined)throw Error("state");J[used]=to;C[used]=Math.sqrt(s[q]*(s[p]+1))/6;used++;}}
 T[i+1]=used;F[i]=Math.exp(s.reduce((a,x)=>a-.32*x*(x-1),0));
 }
 let v=F,nv=new Float64Array(L);
 if(!used)return {pass:true,w:[1],i:0};let hi,lo;
 for(let it=0;it<max;it++){
 hi=0;lo=1e9;let norm=0;
 for(let i=0;i<L;i++){let w=0;for(let k=T[i];k<T[i+1];k++)w+=C[k]*v[J[k]];w/=D[i];let r=w/v[i];hi=Math.max(hi,r);lo=Math.min(lo,r);nv[i]=w;norm=Math.max(norm,w);}
 if(hi<.99999995){let ww=[];for(let i=0;i<L;i++){let a=v[i];for(const x of S[i])for(let z=2;z<=x;z++)a*=Math.sqrt(z);ww.push(a)}const big=ww.reduce((m,x)=>Math.max(m,x),0);return {pass:true,w:ww.map(x=>Math.max(1,Math.round(x/big*1e12))),i:it,hi};}
 if(lo>1.0000001)return {fail:"ratio",i:it,hi,lo};
 for(let i=0;i<L;i++)nv[i]=.5*(v[i]+nv[i]/norm);
 [v,nv]=[nv,v];
 }
 return {fail:"timeout",hi,lo};
}

const sym=[];for(let k=0;k<8;k++)sym.push(Array.from({length:9},(_,i)=>{let r=i/3|0,c=i%3;if(k&1)[r,c]=[c,r];if(k&2)r=2-r;if(k&4)c=2-c;return 3*r+c;}));
function canon(s){let m=Infinity;for(const P of sym){let a=0;for(const j of P)a=a*32+s[j];if(a<m)m=a;}return m;}
function comp(S,w){const m=new Map();for(let i=0;i<S.length;i++){const k=canon(S[i]),a=m.get(k)||[0,0];a[0]+=w[i];a[1]++;m.set(k,a);}return Array.from(m.values(),a=>Math.round(a[0]/a[1]).toString(36)).join(" ");}
function verify(n,u,m,b,block){
 function *parts(n,k){if(k===1){yield [n];return;}for(let q=0;q<=n;q++)for(const t of parts(n-q,k-1))yield [q,...t];}
 const Cs=[2,3,2,3,4,3,2,3,2], del=Array.from({length:9},(_,i)=>32**i);
 const A=Array.from({length:9},(_,i)=>Array.from({length:9},(_,j)=>j).filter(j=>Math.abs(Math.floor(i/3)-Math.floor(j/3))+Math.abs(i%3-j%3)===1));
 const X=[...parts(n,9)], ms=new Map(), vals=block.split(" ").map(x=>BigInt(parseInt(x,36))), F=new Map(), keys=[];
 for(const s of X){const c=canon(s);if(!ms.has(c))ms.set(c,vals[ms.size]);const k=s.reduce((t,x,i)=>t+x*del[i],0);keys.push(k);F.set(k,ms.get(c));}
 if(ms.size!==vals.length||vals.some(x=>x<=0n))throw Error("weights");
 let min=null;
 for(let i=0;i<X.length;i++){const s=X[i],k=keys[i];
 let z=BigInt(150*u*s.reduce((v,x,j)=>v+Cs[j]*x*(x-1),0)-72*m*(n-9)-72*b)*F.get(k);
 for(let q=0;q<9;q++)if(s[q])for(const p of A[q])z-=BigInt(12000*s[q])*F.get(k+del[p]-del[q]);
 if(z<0n)throw Error("row "+n+" "+s);if(min===null||z<min)min=z;}
 return [X.length,String(min)];
}
function tail(U,mu,b,N){const u=Math.round(10*U),m=Math.round(1000*mu),B=Math.round(1000*b);
 const marg=[];for(let j=0;j<=N;j++)for(const w of [2,3,2,3,4,3,2,3,2])marg.push(300*u*j*w);
 marg.sort((a,b)=>a-b);const T=marg.slice(0,N).reduce((a,b)=>a+b,0)-34000*N-72*m*(N-9);
 if(T<72*B||marg[N]<34000+72*m)throw Error("tail");
 if(36*34>17*6*12||36*48>17*6*17||36*68>17*6*24)throw Error("kinetic");
 return T;
}

const pars=[[16,0.47,-0.85,15],[16.8,0.47,-0.802,15],[17,0.47,-0.79,15],[20,0.49,-0.66,14]];
for(const L of [8,10,12,16,20]){
 const count=new Map(), onsite=new Int32Array(L*L);
 for(let y=0;y<L;y++)for(let x=0;x<L;x++){
  const id=i=>((y+Math.floor(i/3))%L)*L+(x+i%3)%L;
  if(new Set(W.map((_,i)=>id(i))).size!==9)throw Error("collision");
  W.forEach((w,i)=>onsite[id(i)]+=w);
  for(const [i,j] of E){const a=id(i),b=id(j),k=Math.min(a,b)+","+Math.max(a,b);count.set(k,(count.get(k)||0)+1);}
 }
 if(count.size!==2*L*L||[...count.values()].some(v=>v!==6)||onsite.some(v=>v!==24))throw Error("geometry");
}
for(const [U,mu,b,N] of pars){
 let count=0,min=null; const blocks=[];
 for(let n=0;n<N;n++){
  const r=solve(n,U,mu,b);
  if(!r.pass)throw Error(JSON.stringify({U,n,...r}));
  const block=comp(rows(n),r.w);
  if(typeof process!=="undefined"&&process.argv.includes("--witness"))blocks.push(block);
  const [l,m]=verify(n,Math.round(10*U),Math.round(1000*mu),Math.round(1000*b),block);
  count+=l;if(min===null||BigInt(m)<BigInt(min))min=m;
 }
 console.log(JSON.stringify({U,mu,b,N,count,min,tail:tail(U,mu,b,N)}));
 if(blocks.length)console.log(JSON.stringify({U,mu,b,N,blocks}));
}

