// Run with Node.js. Floating arithmetic only proposes positive weights; verify() checks BigInt inequalities.
"use strict";

function rows(n){const S=[];function f(a,k,N){if(k===7){S.push([...a,N]);return}for(let i=0;i<=N;i++)f([...a,i],k+1,N-i)}f([],0,n);return S;}
const E=[];for(let i=0;i<4;i++)E.push([i,i+4]);for(let r of [0,4])for(let i=0;i<3;i++)E.push([r+i,r+i+1]);const W=[5, 7.5, 7.5, 5,5,7.5,7.5,5];
const pow=Array.from({length:8},(_,i)=>16**i);const key=s=>s.reduce((a,x,i)=>a+x*pow[i],0);
function solve(n,U,mu,b,max=1200){
 const S=rows(n), L=S.length,M=new Map(S.map((s,i)=>[key(s),i])), T=new Uint32Array(L+1), J=[],C=[],D=[], F=[];
 for(let i=0;i<L;i++){const s=S[i],k=key(s); D.push(U*s.reduce((a,x,j)=>a+W[j]*x*(x-1)/100,0)-mu*(n-8)-b);if(D.at(-1)<=0)return {fail:"diag",d:D.at(-1)};
 for(const e of E)for(let flip=0;flip<2;flip++){const p=e[flip],q=e[1-flip];if(s[q]){J.push(M.get(k+pow[p]-pow[q]));C.push(.2*Math.sqrt(s[q]*(s[p]+1)));}}
 T[i+1]=J.length;F.push(Math.exp(s.reduce((a,x)=>a-.32*x*(x-1),0)));
 }
 let jj=Uint32Array.from(J),cc=Float64Array.from(C),d=Float64Array.from(D), v=Float64Array.from(F),nv=new Float64Array(L);
 if(!jj.length)return {pass:true,w:[1],i:0};let hi,lo;
 for(let it=0;it<max;it++){
 hi=0;lo=1e9;let norm=0;
 for(let i=0;i<L;i++){let w=0;for(let k=T[i];k<T[i+1];k++)w+=cc[k]*v[jj[k]];w/=d[i];let r=w/v[i];hi=Math.max(hi,r);lo=Math.min(lo,r);nv[i]=w;norm=Math.max(norm,w);}
 if(hi<.99999995){let ww=[];for(let i=0;i<L;i++){let a=v[i];for(const x of S[i])for(let z=2;z<=x;z++)a*=Math.sqrt(z);ww.push(a)}const big=ww.reduce((m,x)=>Math.max(m,x),0);return {pass:true,w:ww.map(x=>Math.max(1,Math.round(x/big*1e12))),i:it,hi};}
 if(lo>1.0000001)return {fail:"ratio",i:it,hi,lo};
 for(let i=0;i<L;i++)nv[i]=.5*(v[i]+nv[i]/norm);
 [v,nv]=[nv,v];
 }
 return {fail:"timeout",hi,lo};
}
function canon(s){let ans=Infinity;for(let y=0;y<2;y++)for(let x=0;x<2;x++){let c=0;for(let i=0;i<8;i++){let r=i>>2,t=i%4;c=c*16+s[(r^y)*4+(x?3-t:t)];}ans=Math.min(ans,c);}return ans;}

function verify(U10,m,b,N,blocks){
 const perm=[[0,1,2,3,4,5,6,7],[3,2,1,0,7,6,5,4],[4,5,6,7,0,1,2,3],[7,6,5,4,3,2,1,0]];
 const key=s=>Math.min(...perm.map(p=>p.reduce((k,i)=>16*k+s[i],0)));
 function *enumerate(n,k){if(k===1){yield [n];return;}for(let first=0;first<=n;first++)for(const rest of enumerate(n-first,k-1))yield [first,...rest];}
 const C=[50,75,75,50,50,75,75,50];const E=[[0,1],[1,2],[2,3],[4,5],[5,6],[6,7],[0,4],[1,5],[2,6],[3,7]];
 const marg=[];for(let j=0;j<=N;j++)for(const c of C)marg.push(2*j*c*U10);
 marg.sort((a,b)=>a-b);const tail=marg.slice(0,N).reduce((a,b)=>a+b,0)-5250*N-10*m*(N-8);
 if(tail<b||marg[N]<5250+10*m)throw Error("tail");
 let count=0,min=null;
 for(let n=0;n<N;n++){const S=[...enumerate(n,8)];const vals=blocks[n].split(" ").map(x=>BigInt(parseInt(x,36))), mp=new Map();
 for(const s of S){const k=key(s);if(!mp.has(k))mp.set(k,vals[mp.size]);}
 if(mp.size!==vals.length||vals.some(x=>x<=0n))throw Error("witness shape");
 for(const s of S){const d=U10*s.reduce((a,x,i)=>a+C[i]*x*(x-1),0)-10*m*(n-8)-b;let z=BigInt(d)*mp.get(key(s));
 for(const e of E)for(let f=0;f<2;f++){const p=e[f],q=e[1-f];if(!s[q])continue;const t=[...s];t[p]++;t[q]--;z-=BigInt(2000*s[q])*mp.get(key(t));}
 if(z<0n)throw Error("row "+n+" "+s);if(min===null||z<min)min=z;count++;
 }}
 return {N,count,tail,next:marg[N],min:String(min)};
}

const pars=[[8.5,.2,-1.75,16],[16,.46,-.902,13],[16.8,.45,-.851,13],[17,.46,-.841,13],[20,.48,-.698,12]];
function block(n,w){const s=rows(n),m=new Map();for(let i=0;i<s.length;i++){const k=canon(s[i]);const a=m.get(k)||[0,0];a[0]+=w[i];a[1]++;m.set(k,a);}return Array.from(m.values(),a=>Math.round(a[0]/a[1]).toString(36)).join(" ");}
function finish(U,mu,b,N,blocks){return verify(Math.round(10*U),Math.round(1000*mu),Math.round(10000*b),N,blocks);}

function geometry(L){
 const b=new Map(),s=new Map();
 for(let y=0;y<L;y++)for(let x=0;x<L;x++)for(const rot of [false,true]){
  const k=(r,c)=>((y+(rot?c:r))%L)*L+(x+(rot?r:c))%L;
  const seen=new Set();
  for(let r=0;r<2;r++)for(let c=0;c<4;c++){
   const i=k(r,c),w=(c===0||c===3)?2:3;s.set(i,(s.get(i)||0)+w);seen.add(i);
   for(const [dr,dc] of [[1,0],[0,1]])if(r+dr<2&&c+dc<4){
    const j=k(r+dr,c+dc),h=[Math.min(i,j),Math.max(i,j)].join(",");
    b.set(h,(b.get(h)||0)+1);
   }
  }
  if(seen.size!==8)throw Error("wrapped patch collision");
 }
 if(b.size!==2*L*L||[...b.values()].some(a=>a!==10)||s.size!==L*L||[...s.values()].some(a=>a!==40))throw Error("coverage");
}
for(const L of [8,10,12,16,20])geometry(L);
// Rational hopping radius <=21/40. Comparison weights: 8 on outer sites, 13 on inner sites.
if(40*(8+13)>21*5*8||40*(8+2*13)>21*5*13)throw Error("kinetic comparison");
for(const [U,mu,b,N] of pars){
 const blocks=[];
 for(let n=0;n<N;n++){const r=solve(n,U,mu,b,475);if(!r.pass)throw Error(JSON.stringify({U,n,...r}));blocks.push(block(n,r.w));}
 console.log(JSON.stringify({U,mu,b,...finish(U,mu,b,N,blocks)}));
 if(typeof process!=="undefined" && process.argv.includes("--witness"))console.log(JSON.stringify({U,mu,b,N,blocks}));
}

