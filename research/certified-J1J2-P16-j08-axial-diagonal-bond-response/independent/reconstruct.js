function reconstruct(prior,author){
const S=65536,words=[],bits=Array(S);
for(let x=0;x<S;x++){let b=[];for(let i=0;i<16;i++)if((x&(1<<i))!==0)b.push(i);if(b.length===8){words.push(x);bits[x]=b;}}
const f=(x,y)=>((x+4)%4)+4*((y+4)%4),maps=[];
for(let swap=0;swap<2;swap++)for(let sx of [1,-1])for(let sy of [1,-1])for(let dx=0;dx<4;dx++)for(let dy=0;dy<4;dy++)for(let inv=0;inv<2;inv++){
 let p=Array.from({length:16},(_,i)=>{let x=i%4,y=i>>2;if(swap)[x,y]=[y,x];return 1<<f(sx*x+dx,sy*y+dy)});
 maps.push({p,flip:!!inv,swap});
}
function map(x,m){let w=0;for(let i of bits[x])w|=m.p[i];return m.flip?65535^w:w}
function project(B1){
 let seen=new Uint8Array(S),idx=new Int16Array(S).fill(-1),sg=new Int8Array(S),reps=[],orbits=[];
 for(let w of words){if(seen[w])continue;let o=new Map(),bad=false;for(let m of maps){let v=map(w,m),phase=B1&&m.swap?-1:1;if(o.has(v)&&o.get(v)!==phase)bad=true;else o.set(v,phase)}
  for(let v of o.keys())seen[v]=1;if(bad)continue;
  let k=reps.length;reps.push(w);orbits.push(o.size);for(let [v,s]of o){idx[v]=k;sg[v]=s;}
 }return {idx,sg,reps,orbits}
}
const b=[[],[],[],[]],moves=[[1,0],[0,1],[1,1],[1,-1]];
for(let x=0;x<4;x++)for(let y=0;y<4;y++)for(let k=0;k<4;k++){let a=f(x,y),c=f(x+moves[k][0],y+moves[k][1]);b[k].push([Math.min(a,c),Math.max(a,c)])}
if(new Set(b.flat().map(z=>z.join())).size!==64)throw Error("distinct");
const bonds=b.flatMap((t,k)=>t.map(([i,j])=>({i,j,k,H:k<2?5:4,sign:k%2?-1:1})));
const B=[project(false),project(true)];
function changed(w,i,j){return ((w>>i&1)===(w>>j&1))?w:w^(1<<i)^(1<<j)}
function compression(a){
 const d=a.reps.length,M=Array.from({length:d},()=>new Int32Array(d));
 for(let w of words){let col=a.idx[w];if(col<0)continue;let s=a.sg[w];for(let z of bonds){let v=changed(w,z.i,z.j),row=a.idx[v];M[col][col]-=z.H;if(row>=0)M[row][col]+=2*z.H*s*a.sg[v]}}
 for(let i=0;i<d;i++)for(let j=0;j<d;j++)if(M[i][j]!==M[j][i])throw Error("nonHermitian");
 return M;
}
const C=B.map(compression);
function expand(b,q){let a=Array(S).fill(0n);for(let w of words)if(b.idx[w]>=0)a[w]=BigInt(b.sg[w])*BigInt(q[b.idx[w]]);return a}
const dot=(a,b)=>words.reduce((s,w)=>s+a[w]*b[w],0n);
function action(v,typ){let o=Array(S).fill(0n);for(let w of words){let x=v[w];if(!x)continue;for(let z of bonds){if(typ==="A"&&z.k>=2||typ==="B"&&z.k<2)continue;let k=BigInt(typ==="H"?z.H:z.sign);o[w]-=k*x;o[changed(w,z.i,z.j)]+=2n*k*x;}}return o}
function exactMoment(b,q){let v=expand(b,q),h=action(v,"H"),n=dot(v,v),hh=dot(v,h),hh2=dot(h,h);return{v,n,hh,hh2,delta:n*hh2-hh*hh}}
const pri=[exactMoment(B[0],prior.A.q),exactMoment(B[1],prior.B.q)],q=author.qs,fin=[exactMoment(B[0],q[0]),exactMoment(B[1],q[1])];
for(let i=0;i<2;i++){let p=i?prior.B:prior.A;if(pri[i].n!==BigInt(p.N)||4n*pri[i].hh!==BigInt(p.H))throw Error("old mismatch");}
let spin=pri.map(m=>{let plus=Array(S).fill(0n);for(let w of words)for(let i=0;i<16;i++)if(!(w&(1<<i)))plus[w|(1<<i)]+=m.v[w];return plus.reduce((s,x)=>s+x*x,0n)});
if(spin.some(x=>x!==0n))throw Error("prior spin");
function refit(b,M,q){
 const mat=M.map((r,i)=>Array.from(r,(v,j)=>v/(20*Math.sqrt(b.orbits[i]*b.orbits[j]))));
 let v=Float64Array.from(q,(x,i)=>Number(x)*Math.sqrt(b.orbits[i]));const norm2=x=>Math.sqrt(x.reduce((s,a)=>s+a*a,0));let z=norm2(v);v=v.map(x=>x/z);
 for(let t=0;t<2000;t++){let w=Float64Array.from(mat,(r,i)=>44*v[i]-r.reduce((s,x,j)=>s+x*v[j],0));let z=norm2(w);v=w.map(x=>x/z);}
 let max=Math.max(...v.map((x,i)=>Math.abs(x/Math.sqrt(b.orbits[i]))));return Array.from(v,(x,i)=>Math.round(1e14*x/Math.sqrt(b.orbits[i])/max));
}
const refitQ=[refit(B[0],C[0],prior.A.q),refit(B[1],C[1],prior.B.q)];
let qdiff=refitQ.map((a,i)=>a.map((v,j)=>v-q[i][j]).reduce((s,v)=>Math.max(s,Math.abs(v)),0));
const g=fin[0],e=fin[1],Av=action(g.v,"A"),Bv=action(g.v,"B"),Aold=action(pri[0].v,"A");
const exact={c:dot(e.v,Av),cb:dot(e.v,Bv),meanA:dot(g.v,Av),meanB:dot(g.v,Bv),nA:dot(Av,Av),nB:dot(Bv,Bv),c0:dot(pri[1].v,Aold)};
if(exact.cb||exact.meanA||exact.meanB||!exact.c)throw Error("selection");
let checks=0,gens=[{swap:0,sx:1,sy:1,dx:1,dy:0,inv:0},{swap:0,sx:1,sy:1,dx:0,dy:1,inv:0},{swap:0,sx:-1,sy:1,dx:0,dy:0,inv:0},{swap:0,sx:1,sy:-1,dx:0,dy:0,inv:0},{swap:1,sx:1,sy:1,dx:0,dy:0,inv:0},{swap:0,sx:1,sy:1,dx:0,dy:0,inv:1}].map(z=>({p:Array.from({length:16},(_,i)=>{let x=i%4,y=i>>2;if(z.swap)[x,y]=[y,x];return 1<<f(z.sx*x+z.dx,z.sy*y+z.dy)}),flip:!!z.inv,swap:z.swap}));
for(let w of words)for(let j=0;j<gens.length;j++){let x=map(w,gens[j]);if(Av[x]!==Av[w]*(j===4?-1n:1n)||Bv[x]!==Bv[w]*(j===2||j===3?-1n:1n))throw Error("operator chars"); checks+=2;}
const strip=m=>({n:m.n,hh:m.hh,hh2:m.hh2,delta:m.delta});
return{words:words.length,groups:maps.length,dimensions:B.map(x=>x.reps.length),reps:B.map(x=>x.reps),orbitNorms:B.map(x=>x.orbits),bondCounts:b.map(x=>x.length),spin,checks,qdiff,refitQ,initial:pri.map(strip),refined:fin.map(strip),exact};
}