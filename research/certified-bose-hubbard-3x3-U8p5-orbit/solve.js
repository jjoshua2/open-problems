// Node.js. BigInt row certification is mandatory; floating iteration only proposes weights.
"use strict";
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


function sector(n,U,mu,b) {
 const reps=[], pmap=new Map(), M=new Map();
 let all=0;function rec(a,j,left){if(j===8){a[8]=left;const k=canon(a),id=key(a);pmap.set(id,k);if(!M.has(k)){M.set(k,reps.length);reps.push(a.slice());}all++;return;}
 for(let x=0;x<=left;x++){a[j]=x;rec(a,j+1,left-x);}}
 rec(Array(9).fill(0),0,n);
 const L=reps.length, from=[], T=new Uint32Array(L+1), J=new Uint32Array(24*L), C=new Float64Array(24*L), A=new Uint32Array(24*L), d=new Float64Array(L), V=new Float64Array(L), sF=new Float64Array(L), di=new Int32Array(L);let used=0;
 for(let i=0;i<L;i++){
  const s=reps[i],k=key(s);
  di[i]=Math.round(10*U)*150*s.reduce((a,x,j)=>a+W[j]*x*(x-1),0)-Math.round(1000*mu)*72*(n-9)-Math.round(1000*b)*72;
  d[i]=di[i]/72000;
  if(d[i]<=0)throw Error("Diagonal sector "+n);
  sF[i]=Math.sqrt(s.reduce((a,x)=>{for(let q=2;q<=x;q++)a*=q;return a;},1));
  V[i]=Math.exp(s.reduce((a,x)=>a-.32*x*(x-1),0));
  for(const e of E)for(let z=0;z<2;z++){const p=e[z],q=e[1-z];
   if(s[q]){const idx=M.get(pmap.get(k+pow[p]-pow[q]));
    if(idx===undefined)throw Error("transition index");
    J[used]=idx; C[used]=Math.sqrt(s[q]*(s[p]+1))/6; A[used]=12000*s[q]; used++;}}
  T[i+1]=used;
 }
 let v=V,w=new Float64Array(L),final;
 for(let it=0;it<=500;it++){
  let hi=0,norm=0;
  for(let i=0;i<L;i++){let x=0;for(let t=T[i];t<T[i+1];t++)x+=C[t]*v[J[t]];
   w[i]=x/d[i];hi=Math.max(hi,w[i]/v[i]);norm=Math.max(norm,w[i]);}
  if(hi<.9999999){
   let max=0,minPos=Infinity;for(let i=0;i<L;i++){max=Math.max(max,v[i]*sF[i]);minPos=Math.min(minPos,v[i]*sF[i]);}
   if(!(minPos>0&&Number.isFinite(max/minPos)))throw Error('scale');
   const roundScale=Math.max(1e12,1e10*max/minPos);
   final=Array.from(v,(x,i)=>BigInt(Math.round(x*sF[i]/max*roundScale)));break;
  }
  for(let i=0;i<L;i++)w[i]=(v[i]+w[i]/norm)/2;
  [v,w]=[w,v];
 }
 if(!final)throw Error("proposal did not qualify sector "+n);
 let min=null;
 for(let i=0;i<L;i++){let residual=BigInt(di[i])*final[i];
  for(let t=T[i];t<T[i+1];t++)residual-=BigInt(A[t])*final[J[t]];
  if(residual<0n)throw Error("integer inequality "+n+" "+i);
  if(min===null||residual<min)min=residual;}
 return {all,orbits:L,margin:String(min),block:final.map(x=>x.toString(36)).join(" ")};
}
function verifySym(){
 const edge=new Set(E.map(e=>e.slice().sort((a,b)=>a-b).join(",")));
 for(const P of sym){
  if(new Set(P).size!==9||P.some((j,i)=>W[j]!==W[i]))throw Error("onsite symmetry");
  if(E.some(e=>!edge.has(e.map(i=>P[i]).sort((a,b)=>a-b).join(","))))throw Error("edge symmetry");
 }
}

function base36(str){let out=0n;for(const c of str)out=36n*out+BigInt(parseInt(c,36));return out;}
function replay(n,block){
 const F=new Map(),reps=[];
 for(const s of rows(n)){const k=canon(s);if(!F.has(k)){F.set(k,F.size);reps.push(s);}}
 const values=block.split(" ").map(base36);
 if(values.length!==reps.length||values.some(x=>x<=0n))throw Error("shape");
 let min=null;
 for(let i=0;i<reps.length;i++){
  const s=reps[i];
  let off=BigInt(12750*s.reduce((z,x,j)=>z+W[j]*x*(x-1),0)-12960*(n-9)+122400)*values[i];
  for(let q=0;q<9;q++)if(s[q])for(let p=0;p<9;p++){
   if(Math.abs(p%3-q%3)+Math.abs(Math.floor(p/3)-Math.floor(q/3))!==1)continue;
   const t=s.slice();t[p]++;t[q]--;
   off-=12000n*BigInt(s[q])*values[F.get(canon(t))];
  }
  if(off<0n)throw Error("independent row "+n+" "+i);
  if(min===null||off<min)min=off;
 }
 return String(min);
}
verifySym();const tailValue=tail(8.5,.18,-1.7,18);
let all=0,orbits=0,min=null;
for(let n=0;n<18;n++){
 const r=sector(n,8.5,.18,-1.7);
 if(replay(n,r.block)!==r.margin)throw Error("independent margin");
 all+=r.all;orbits+=r.orbits;
 if(min===null||BigInt(r.margin)<BigInt(min))min=r.margin;
 if(typeof process!=="undefined"&&process.argv.includes("--witness"))console.log(JSON.stringify({n,block:r.block}));
}
console.log(JSON.stringify({all,orbits,min,tailValue}));
