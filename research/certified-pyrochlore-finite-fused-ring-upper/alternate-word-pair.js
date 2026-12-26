
const assert=(x,m)=>{if(!x)throw Error(m||'assert')};
const I={f:0,k:0,s:1},par=Uint8Array.from({length:65536},(_,i)=>i?0:0);
for(let i=1;i<65536;i++)par[i]=par[i>>1]^(i&1);
function op(site,c){let b=1<<site;return c===0?{f:b,k:0,s:1}:c===1?{f:b,k:b,s:-1}:{f:0,k:b,s:1}}
function mul(A,B){return{f:A.f^B.f,k:A.k^B.k,s:A.s*B.s*(par[A.k&B.f]?-1:1)}}
function adj(A){return{...A,s:A.s*(par[A.f&A.k]?-1:1)}}
function engine(states,q,g){
 let full=new Int32Array(65536);for(let i=0;i<states.length;i++)full[states[i]]=q[i];let norm=q.reduce((s,x)=>s+x*x,0);
 assert(states.every((s,i)=>q[i]===full[65535^s])&&norm>0&&states.length*4096**2*108<2**53);
 let memo=new Map(),hmemo=new Map();
 function mom(A){let {f,k,s}=A;if(par[f]||par[k]||par[f&k])return 0;let key=f+65536*k;if(!memo.has(key)){let v=0;for(let j=0;j<states.length;j++){let x=states[j];v+=q[j]*full[x^f]*(par[x&k]?-1:1)}assert(Number.isSafeInteger(v)&&Math.abs(v)<=norm);memo.set(key,v)}return s*memo.get(key)}
 const hops=g.internal.flatMap(([a,b])=>[0,1,2].map(c=>({O:mul(op(a,c),op(b,c)),s:c===1?-1:1})));
 function gram(A,B){return mom(mul(adj(A),B))}
 function ins(A,B,site,c){return mom(mul(mul(adj(A),op(site,c)),B))}
 function hloc(A,B){let key=[A.f,A.k,A.s,B.f,B.k,B.s].join(',');if(!hmemo.has(key)){let v=0;for(let {O,s} of hops)v+=s*mom(mul(mul(adj(A),O),B));assert(Number.isSafeInteger(v));hmemo.set(key,v)}return hmemo.get(key)}
 function stats(){return {mom:memo.size,hloc:hmemo.size}}
 return{norm,gram,ins,hloc,stats};
}
function trialTerms(m,seams,g){
 const term0={ops:Array(m).fill(I),c:1};
 let R=[term0];for(let [z,w] of seams)for(let [u,v] of g.seam)for(let c=0;c<3;c++){let ops=Array(m).fill(I);ops[z]=op(u,c);ops[w]=op(v,c);R.push({ops,c:c===1?-1:1});}
 return [term0,R.slice(1)];
}
function pairMat(A,B,m,seams,g,eng){
 let G=0n,H=0n;
 function prodExcept(gs,i,j=-1){let p=1n;for(let z=0;z<m;z++)if(z!==i&&z!==j){if(!gs[z])return 0n;p*=BigInt(gs[z])}return p}
 for(let a of A)for(let b of B){let gs=a.ops.map((o,i)=>eng.gram(o,b.ops[i])),coef=BigInt(a.c*b.c);G+=coef*prodExcept(gs,-1);
   let h=0n;for(let i=0;i<m;i++){let p=prodExcept(gs,i);if(p)h+=p*BigInt(eng.hloc(a.ops[i],b.ops[i]))}
   for(let [i,j] of seams){let p=prodExcept(gs,i,j);if(!p)continue;let vv=0n;for(let [u,w] of g.seam)for(let c=0;c<3;c++){let x=eng.ins(a.ops[i],b.ops[i],u,c),y=eng.ins(a.ops[j],b.ops[j],w,c);vv+=BigInt(c===1?-1:1)*BigInt(x)*BigInt(y)}
      h+=p*vv;
   }
   H+=coef*h;
 }
 return {G,H};
}
function evaluate(states,q,g,m,seams){
 let eng=engine(states,q,g),[P,V]=trialTerms(m,seams,g),A=[[P],V],G=[],H=[];
 for(let i=0;i<2;i++){G[i]=[];H[i]=[];for(let j=0;j<2;j++){let v=pairMat(A[i],A[j],m,seams,g,eng);G[i][j]=v.G;H[i][j]=v.H}}
 assert(G[0][1]===0n&&G[1][0]===0n&&H[0][1]===H[1][0]);
 let G0=Number(G[0][0]),G1=Number(G[1][1]),a=Number(H[0][0])/G0,b=Number(H[0][1])/Math.sqrt(G0*G1),d=Number(H[1][1])/G1,l=(a+d-Math.sqrt((a-d)**2+4*b*b))/2,c=(l-a)/b*Math.sqrt(G0/G1);
 let den=100000000n,n=BigInt(Math.round(c*Number(den))),norm=den*den*G[0][0]+n*n*G[1][1],num=den*den*H[0][0]+2n*den*n*H[0][1]+n*n*H[1][1];assert(norm>0n);
 return {m,seams,G:G.map(x=>x.map(String)),H:H.map(x=>x.map(String)),coeff:[den.toString(),n.toString()],num:num.toString(),norm:norm.toString(),E:Number(num)/Number(norm)/(64*m),product:a/(64*m),stats:eng.stats()};
}
