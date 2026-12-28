function run(row,prior,part){
const pc=w=>{let n=0;while(w){w&=w-1;n++}return n},words=Array.from({length:65536},(_,x)=>x).filter(x=>pc(x)===8),F=10n**18n,gerr=BigInt(prior.err0),errP=gerr,errPur=4n*gerr,ce=(a,b)=>a>=0n?(a+b-1n)/b:a/b,fl=(a,b)=>-ce(-a,b);
let mn=new Int32Array(65536).fill(-1),reps=[];for(let w of words){if(mn[w]>=0)continue;let orbit=new Set;for(let sx of [1,-1])for(let sy of [1,-1])for(let dx=0;dx<4;dx++)for(let dy=0;dy<4;dy++){let t=0;for(let i=0;i<16;i++)if(w>>i&1)t|=1<<(((sx*(i%4)+dx)&3)+4*((sy*(i>>2)+dy)&3));orbit.add(t);orbit.add(t^65535)}let j=reps.length;if(Math.min(...orbit)!==w)throw Error("orbit order");for(let t of orbit)mn[t]=j;reps.push(w)}
if(reps.length!==row.spin.g.q.length)throw Error("chart");let q=row.spin.g.q.map(BigInt),Z=words.reduce((s,w)=>s+q[mn[w]]**2n,0n);if(Z!==BigInt(prior.Z))throw Error("norm");
let A=[],B=[];for(let i=0;i<16;i++)((part==='checker'?((i%4+(i>>2))%2===0):i%4<2)?A:B).push(i);
let bits=(w,sites)=>sites.reduce((s,i,j)=>s|((w>>i&1)<<j),0),Q=Array.from({length:256},()=>Array(256).fill(0n));for(let w of words)Q[bits(w,A)][bits(w,B)]=q[mn[w]];
let groups=Array.from({length:9},(_,m)=>Array.from({length:256},(_,w)=>w).filter(w=>pc(w)===m)),sw=Array.from({length:256},(_,w)=>{let v=[];for(let i=0;i<8;i++)if(w>>i&1)for(let j=0;j<8;j++)if(!(w>>j&1))v.push(w^(1<<i)^(1<<j));return v}),diag=Array.from({length:256},(_,w)=>BigInt((pc(w)-4)**2+4));
function cas(M){return M.map((r,w)=>{let g=groups[8-pc(w)],z=Array(256).fill(0n);for(let j of g){let a=diag[w]*r[j];for(let k of sw[w])a+=M[k][j];z[j]=a}return z})}
function norm(M){return M.reduce((s,r,i)=>s+groups[8-pc(i)].reduce((a,j)=>a+r[j]*r[j],0n),0n)}
function gram(M){let G=Array.from({length:256},()=>Array(256).fill(0n)),p=0n;for(let k=0;k<=8;k++)for(let i of groups[k])for(let j of groups[k])if(j<=i){let z=groups[8-k].reduce((a,l)=>a+M[i][l]*M[j][l],0n);G[i][j]=G[j][i]=z;p+=(i===j?1n:2n)*z*z}return{G,p}}
let raw=gram(Q),all=[],Dall=1n,gcd=(a,b)=>b?gcd(b,a%b):a,proj=[],pCapL=0n,pCapU=0n;
let bound=(n,d,err)=>[fl(n*F,d)-err,ce(n*F,d)+err].map(x=>x<0n?0n:x>F?F:x);
for(let s=0;s<=4;s++){let e=BigInt(s*(s+1)),D=1n,P=Q.map(r=>r.slice());for(let t=0;t<=4;t++)if(t!==s){let et=BigInt(t*(t+1));D*=e-et;let C=cas(P);P=P.map((r,i)=>r.map((a,j)=>C[i][j]-et*a))}
if(D<0n){D=-D;P=P.map(r=>r.map(a=>-a))}let test=cas(P);if(test.some((r,i)=>r.some((a,j)=>a!==e*P[i][j])))throw Error("eigen");Dall=Dall/gcd(Dall,D)*D;proj.push({P,D});
let n=norm(P),g=gram(P),p=bound(n,D*D*Z,errP),pur=bound(g.p,D**4n*Z*Z,errPur),dim=BigInt(2*s+1);
pCapL+=fl(p[0]*p[0],F*dim);pCapU+=ce(p[1]*p[1],F*dim);
all.push({s,D,n,p,purN:g.p,pur,deficitLower:fl(p[0]*p[0],F*dim)-pur[1]})}
for(let i=0;i<256;i++)for(let j of groups[8-pc(i)]){let a=0n;for(let {P,D}of proj)a+=P[i][j]*(Dall/D);if(a!==Dall*Q[i][j])throw Error("projector sum")}
let purity=bound(raw.p,Z*Z,errPur),lin=[F-purity[1],F-purity[0]];
return JSON.parse(JSON.stringify({j:row.v,part,A,B,full:words.length,reps:reps.length,Z,rawPur:raw.p,purity,lin,pCap:[pCapL,pCapU],multiplicityDeficit:pCapL-purity[1],all},(k,v)=>typeof v==="bigint"?String(v):v))}
return run;