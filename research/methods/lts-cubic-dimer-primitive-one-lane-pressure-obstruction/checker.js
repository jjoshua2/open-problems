// Hosted JS only. Floating proposal, exact integer verification of each row.
const run=function run(C=15,steps=300){
const gcd=(a,b)=>b?gcd(b,a%b):a, pc=x=>{let z=0;while(x){x&=x-1;z++}return z};
const rows=[];
for(let c=5;c<=C;c+=2) {
 let odd=0;for(let i=1;i<c;i+=2)odd|=1<<i;
 const masks=[];for(let m=0;m<(1<<c);m++){const k=pc(m^odd);if(k===(c-1)/2||k===(c+1)/2)masks.push(m)}
 const ids=new Int32Array(1<<c).fill(-1);masks.forEach((m,i)=>ids[m]=i);
 for(let a=1;a<c;a+=2)for(let b=a+2;b<c;b+=2){
 if(gcd(gcd(a,b),c)!==1)continue;
 const edges=masks.map(m=>{const dest=m&1?[m>>1]:[a,b,c].filter(d=>!(m&(1<<d))).map(d=>(m>>1)|(1<<(d-1)));return dest.map(k=>{if(ids[k]<0)throw "sector";return ids[k]})});
 let v=new Float64Array(masks.length).fill(1e10);
 for(let it=0;it<steps;it++){let z=Float64Array.from(edges,e=>e.reduce((s,i)=>s+v[i],0)),w=Float64Array.from(edges,(e,i)=>v[i]+e.reduce((s,j)=>s+z[j],0)),mx=0;for(const x of w)mx=Math.max(mx,x);v=Float64Array.from(w,x=>Math.max(1,Math.floor(x/mx*1e10)))}
 let loN=0n,loD=1n,hiN=0n,hiD=1n,first=true;
 for(let i=0;i<v.length;i++){const n=edges[i].reduce((z,j)=>z+edges[j].reduce((z,k)=>z+BigInt(v[k]),0n),0n),d=BigInt(v[i]);if(first||n*loD<loN*d){loN=n;loD=d}if(n*hiD>hiN*d){hiN=n;hiD=d}first=false}
 rows.push({a,b,c,dim:v.length,lower:[String(loN),String(loD)],upper:[String(hiN),String(hiD)],logLower:0.5*Math.log(Number(loN)/Number(loD)),logUpper:0.5*Math.log(Number(hiN)/Number(hiD))})
 }
}
return rows
};
const control=function control() {
 const assert=(x)=>{if(!x)throw Error("assert")};
 function brute(a,b,c,M){
 assert(M%2===0&&M>2*c);
 const adj=Array.from({length:M},(_,i)=>[a,b,c,-a,-b,-c].map(d=>(i+d+M)%M));
 assert(adj.every(e=>new Set(e).size===6));
 const memo=new Map([[0,1n]]);
 function f(mask){if(memo.has(mask))return memo.get(mask);let i=0;while(!(mask&(1<<i)))i++;let x=0n;for(const j of adj[i])if(mask&(1<<j))x+=f(mask^(1<<i)^(1<<j));memo.set(mask,x);return x}
 return f((1<<M)-1)
 }
 function trace(a,b,c,M){const D=1<<c,ed=Array.from({length:D},(_,m)=>m&1?[m>>1]:[a,b,c].filter(d=>!(m&(1<<d))).map(d=>(m>>1)|(1<<(d-1))));let z=0n;
 for(let m=0;m<D;m++){let v=Array(D).fill(0n);v[m]=1n;for(let k=0;k<M;k++){let w=Array(D).fill(0n);for(let i=0;i<D;i++)for(const j of ed[i])w[j]+=v[i];v=w}z+=v[m]}return z}
 const rows=[];for(const [a,b,c,M] of [[1,3,5,12],[1,3,5,14],[1,5,7,16],[3,5,7,16]]){const x=brute(a,b,c,M),y=trace(a,b,c,M);assert(x===y);rows.push([a,b,c,M,String(x)])}
 let rejects=0;for(const x of [[1,3,5,10],[1,3,5,13]]){try{brute(...x)}catch(e){rejects++}}assert(rejects===2);
 // Exact exp(2*pending upper) < exp(.904) < 2.48. Sum through j=20 with
 // common denom 250^20*20!, plus next term geometric tail ≤ 22/21.
 let fact=1n;for(let j=1n;j<=21n;j++)fact*=j;
 const D=250n**21n*fact;let S=0n,fi=1n;for(let j=0n;j<=20n;j++){if(j)fi*=j;S+=226n**j*(D/(250n**j*fi))}
 const next=226n**21n;assert((21n*S+22n*next)*100n<248n*21n*D);
 assert(2n*4517755n*250n<226n*10000000n);
 return {rows,rejects,expUpper:"248/100"}
};
const rows=run();
if(rows.length!==55)throw Error("census");
const {rows:literal,rejects}=control();
const D=5000n**21n*Array.from({length:21},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n);let S=0n,f=1n;for(let j=0n;j<=20n;j++){if(j)f*=j;S+=4559n**j*(D/(5000n**j*f))}const n=4559n**21n;if(!((21n*S+22n*n)*1000n<2489n*21n*D))throw Error("exp");if(!rows.every(x=>1000n*BigInt(x.lower[0])>2489n*BigInt(x.lower[1])))throw Error("row");
console.log(JSON.stringify({rows,literal,rejects,verdict:"all 55 strip pressure>.4559"}));
