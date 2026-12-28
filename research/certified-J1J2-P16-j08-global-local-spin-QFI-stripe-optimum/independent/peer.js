function audit(orig,heis,author){
const pc=x=>x.toString(2).replace(/0/g,'').length;let B=[];function choose(begin,n,w){if(!n){B.push(w);return}for(let j=begin;j<=16-n;j++)choose(j+1,n-1,w+2**j)}choose(0,8,0);B.sort((a,b)=>a-b);let ix=new Map(B.map((w,i)=>[w,i]));if(B.length!==12870)throw Error("census");
const funcs=[(x,y)=>[(x+1)%4,y],(x,y)=>[x,(y+1)%4],(x,y)=>[(4-x)%4,y],(x,y)=>[y,x]],maps=funcs.map(f=>Array.from({length:16},(_,i)=>{let [x,y]=f(i%4,Math.floor(i/4));return x+4*y}));
const mapWord=(w,p)=>{let t=0;for(let i=0;i<16;i++)if(w>>>i&1)t+=2**p[i];return t};
let orbits=new Map,reps=[],sizes=[];for(let w of B)if(!orbits.has(w)){let k=reps.length;reps.push(w);let frontier=[w];orbits.set(w,k);for(let j=0;j<frontier.length;j++){let u=frontier[j];for(let v of [...maps.map(p=>mapWord(u,p)),u^65535]){if(!ix.has(v))throw Error("bad word");if(orbits.has(v)){if(orbits.get(v)!==k)throw Error("orbit collision")}else{orbits.set(v,k);frontier.push(v)}}}sizes.push(frontier.length)}
if(orbits.size!==B.length||reps.length!==107||orig.qs[0].length!==107)throw Error("orbit census");let q=B.map(w=>BigInt(orig.qs[0][orbits.get(w)]));let chars=0;
for(let [j,w]of B.entries())for(let u of [...maps.map(p=>mapWord(w,p)),w^65535]){if(q[j]!==q[ix.get(u)])throw Error("char");chars++}
let edges=[];for(let y=0;y<4;y++)for(let x=0;x<4;x++){let i=x+4*y;for(let [dx,dy,v] of [[1,0,5n],[0,1,5n],[1,1,4n],[-1,1,4n]]){let j=(x+dx+4)%4+4*((y+dy)%4);edges.push([i,j,v])}}
let ek=(i,j,v)=>[Math.min(i,j),Math.max(i,j),String(v)].join(",");let em=new Set(edges.map(e=>ek(...e)));if(em.size!==64||edges.filter(x=>x[2]===5n).length!==32)throw Error("edges");let edgeChecks=0;for(let p of maps)for(let [i,j,v]of edges){if(!em.has(ek(p[i],p[j],v)))throw Error("edge transform");edgeChecks++}
let Kvec=q.map(x=>-288n*x),flips=0;for(let [i,w]of B.entries())for(let [a,b,v]of edges){let f=(w>>>a&1)!==(w>>>b&1),z=f?w^(2**a+2**b):w;Kvec[ix.get(z)]+=2n*v*q[i];flips+=+f}
let N=0n,H=0n,K=0n;let mis=Array.from({length:16},()=>Array(16).fill(0n));for(let i=0;i<B.length;i++){let z=q[i]*q[i],w=B[i];N+=z;H+=q[i]*Kvec[i];K+=Kvec[i]*Kvec[i];for(let a=0;a<16;a++)for(let b=a+1;b<16;b++)if((w>>>a&1)!==(w>>>b&1))mis[a][b]+=z}
let V=N*K-H*H;for(let [k,v]of Object.entries({n:N,hh:H,hh2:K,delta:V}))if(String(v)!==orig.refined[0][k])throw Error("prior "+k);
let cov=Array.from({length:16},(_,a)=>Array.from({length:16},(_,b)=>a===b?N:N-2n*mis[Math.min(a,b)][Math.max(a,b)]));
let phase=Array.from({length:16},(_,k)=>Array.from({length:16},(_,i)=>((k%4)*(i%4)+Math.floor(k/4)*Math.floor(i/4))%4));
let cos=[1,0,-1,0],sin=[0,1,0,-1],gram=0;for(let a=0;a<16;a++)for(let b=0;b<16;b++){let c=[0,0];for(let i=0;i<16;i++){let p=(phase[a][i]-phase[b][i]+4)%4;c[0]+=cos[p];c[1]+=sin[p]}if(c[0]!== (a===b?16:0)||c[1]!==0)throw Error("unitary");gram++}
let moment=phase.map(p=>{let out=0n;let masks=[0,0,0,0];for(let i=0;i<16;i++)masks[p[i]]+=2**i;for(let j=0;j<B.length;j++){let x=B[j];let c=masks.map(m=>2*pc(x&m)-pc(m));out+=BigInt((c[0]-c[2])**2+(c[1]-c[3])**2)*q[j]*q[j]}return out});
let covarianceMom=phase.map(p=>{let r=0n,im=0n;for(let i=0;i<16;i++)for(let j=0;j<16;j++){let k=(p[i]-p[j]+4)%4;r+=BigInt(cos[k])*cov[i][j];im+=BigInt(sin[k])*cov[i][j]}if(im!==0n)throw Error("hermitian");return r});
if(moment.some((v,k)=>v!==covarianceMom[k]))throw Error("cov discrepancy");
const F=10n**30n,T=10n**12n,dist=20n*N*(-9776000000000n)-H*T;if(dist<=0n||V<0n)throw Error("pole");
if(String(dist)!==orig.refined[0].dist)throw Error("prior dist");
let tar=2n*V*T*T*F*F,den=dist*dist,hi=1n;while(hi*hi*den<=tar)hi*=2n;let lo=0n;while(hi-lo>1n){let mid=(hi+lo)/2n;if(mid*mid*den>tar)hi=mid;else lo=mid}let e=hi,err=512n*e;
let floor=(a,b)=>{let q=a/b;return a<0n&&a%b!==0n?q-1n:q},ceil=(a,b)=>-floor(-a,b);
let starMaps=[];for(let u of [1,-1])for(let v of [1,-1])for(let sw of [false,true])starMaps.push(k=>{let x=k%4,y=Math.floor(k/4);if(sw)[x,y]=[y,x];return ((u*x+4)%4)+4*((v*y+4)%4)});
let names=new Map;for(let k=0;k<16;k++)if(!names.has(k)){let ss=new Set(starMaps.map(f=>f(k)));let rep=Math.min(...ss),x=rep%4,y=Math.floor(rep/4);for(let j of ss)names.set(j,[x,y].join(","))}
let rows=moment.map((v,k)=>({k:[k%4,Math.floor(k/4)],star:names.get(k),raw:String(v),F:(k===0?[0n,0n]:[floor(v*F,N)-err,ceil(v*F,N)+err]).map(String)}));
let stars=[];for(let key of new Set(rows.map(x=>x.star))){let a=rows.filter(x=>x.star===key),l=a.map(x=>BigInt(x.F[0])).reduce((a,b)=>a>b?a:b),h=a.map(x=>BigInt(x.F[1])).reduce((a,b)=>a<b?a:b);if(l>h)throw Error("empty");stars.push({star:key,multiplicity:a.length,F:[l,h].map(String),eigen:[floor(l,16n),ceil(h,16n)].map(String)})}
let s=stars.find(x=>x.star==="2,0").F.map(BigInt),cc=stars.find(x=>x.star==="2,2").F.map(BigInt),next=stars.filter(x=>x.star!=="2,0").map(x=>BigInt(x.F[1])).reduce((a,b)=>a>b?a:b),old=heis.clusters.find(x=>x.w===4).F.map(BigInt);
let control=[0,1].map(dir=>{let ds=[];for(let y=0;y<4;y++)for(let x=0;x<4;x++){if(dir===0&&x%2===0)ds.push([x+4*y,x+1+4*y]);if(dir===1&&y%2===0)ds.push([x+4*y,x+4*(y+1)])}if(ds.length!==8||new Set(ds.flat()).size!==16)throw Error("dimers");return phase.map(p=>ds.reduce((s,[i,j])=>s+2-2*cos[(p[i]-p[j]+4)%4],0))});
let ans={N:String(N),H:String(H),K:String(K),states:B.length,orbits:reps.length,flips,bonds:edges.length,error:String(e),cov:cov.map(x=>x.map(String)),rows,stars,control,checkerRatio:String(floor(s[0]*F,cc[1])),nextRatio:String(floor(s[0]*F,next)),heisMinus:String(old[0]-s[1]),primary:[s[0]>next,s[0]>=2n*cc[1],2n*s[0]>=3n*next],secondary:[s[0]>=32n*F,old[0]-s[1]>=20n*F]};
for(let [k,v]of Object.entries(ans))if(JSON.stringify(v)!==JSON.stringify(author[k]))throw Error("mismatch "+k);
return {ans,checks:{chars,edgeChecks,gram,scatter:B.length*edges.length,orbits:sizes.length,orbitTotal:sizes.reduce((a,b)=>a+b,0),covarianceEntries:256,FourierDirect:16,rootStrict:e*e*den>tar&&(e-1n)**2n*den<=tar,topStarModes:rows.filter(x=>x.star==="2,0").map(x=>x.k)}}
}
const fs=require('fs'); const [d,h,a]=process.argv.slice(2).map(x=>JSON.parse(fs.readFileSync(x,'utf8'))); console.log(JSON.stringify(audit(d,h,a),null,2));
