function auditDirectional(rows){
const N=504,T=10n**12n,B=T*T,abs=x=>x<0n?-x:x,ceil=(a,b)=>a>=0n?(a+b-1n)/b:a/b,floor=(a,b)=>-ceil(-a,b),pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
function car(x,i,j){if(!((x>>j)&1)||((x>>i)&1))return null;let s=(-1)**pc(x&((1<<j)-1));x^=1<<j;s*=(-1)**pc(x&((1<<i)-1));return[x|(1<<i),s]}
function det(M){if(!M.length)return 1n;let d=0n;for(let j=0;j<M.length;j++)d+=(j%2?-1n:1n)*M[0][j]*det(M.slice(1).map(r=>r.filter((_,k)=>k!==j)));return d}
let sectors=[];for(let k=0;k<=4;k++){let basis=Array.from({length:16},(_,x)=>x).filter(x=>pc(x)===k),ix=new Map(basis.map((x,i)=>[x,i])),W=basis.map(x=>basis.map(()=>0n));for(let i=0;i<basis.length;i++)for(let j=0;j<3;j++)for(let rev=0;rev<2;rev++){let r=car(basis[i],j+rev,j+1-rev);if(r)W[ix.get(r[0])][i]+=BigInt(r[1]*(j===1?2:1))}
let Q=W.map((r,i)=>r.map((_,j)=>(i===j?8n:0n)-r.reduce((s,v,k)=>s+v*W[k][j],0n))),mn=null,zero=0,count=0;for(let m=1;m<1<<basis.length;m++){let ids=Array.from({length:basis.length},(_,i)=>i).filter(i=>(m>>i)&1),d=det(ids.map(i=>ids.map(j=>Q[i][j])));if(d<0n)throw Error("current");if(!d)zero++;mn=mn===null||d<mn?d:mn;count++}sectors.push({k,dim:basis.length,min:String(mn),zero,count})}
let pairchecks=[];for(let offset of [0,1]){let pairs=Array.from({length:N/2},(_,i)=>[(2*i+offset)%N,(2*i+offset+1)%N]),site=Array(N).fill(0),sum=Array(N).fill(0),seam=0,weights=[];for(let [a,b] of pairs){site[a]++;site[b]++;if(a===N-1&&b===0)seam++;let f=Array(N).fill(0);f[a]=1;f[b]=-1;let nz=[];for(let i=0;i<N;i++){let v=f[i]-f[(i+1)%N];if(v)nz.push(Math.abs(v));sum[i]+=v*v}if(nz.sort().join()!=="1,1,2")throw Error("pair current");weights.push(nz)}
if(site.some(x=>x!==1)||sum.some((v,i)=>v!==((i%2===offset)?4:2)))throw Error("fsum");pairchecks.push({offset,seam,internal:sum.filter(x=>x===4).length,external:sum.filter(x=>x===2).length})}
let exact=[];for(let row of rows){let G=BigInt(row.G),U=BigInt(row.U); // 504c+252u=2016*g²−6.3; use exact numerator
let reserve=2016n*G*G-63n*B/10n,K=-U-ceil(reserve,T);if(String(K)!==row.K)throw Error("K");let q=[];for(let r of row.rows){let f=r.kind==="all"?K-252n*T:floor(3n*K,4n),M=BigInt(r.M),v=floor(f*f,M*T); // g² V^3/(omega V+F)^2 with exact V=F²/M
// reform rational through Vn=f², Vd=M*T², F=f/T, omega=1/2
let vn=f*f,vd=M*B,Fn=f,FD=T,denomN=vn*FD+2n*Fn*vd,denomD=2n*vd*FD;
let pn=G*G*vn**3n*denomD**2n,pd=B*vd**3n*denomN**2n,R=floor(T*pn,pd);if(String(v)!==r.V||String(R)!==r.R||String(f)!==r.F)throw Error("row");q.push({kind:r.kind,name:r.name,F:String(f),V:String(v),R:String(R)})}exact.push({G:row.G,K:String(K),rows:q})}
return{sectors,pairchecks,exact}
}
if(typeof module!=="undefined")module.exports={auditDirectional};
