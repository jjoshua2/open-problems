function audit(q,ar,br){
const pop=w=>{let x=0;for(;w;w>>>=1)x+=w&1;return x},words=Array.from({length:65536},(_,i)=>i).filter(i=>pop(i)===8),site=(x,y)=>((x+4)&3)+4*((y+4)&3);
const perms=[(x,y)=>site(x+1,y),(x,y)=>site(x,y+1),(x,y)=>site(-x,y),(x,y)=>site(x,-y),(x,y)=>site(y,x)].map(p=>Array.from({length:16},(_,i)=>p(i%4,i>>2)));
const image=(w,p)=>p.reduce((v,a,i)=>v|(((w>>i)&1)<<a),0);
const maps=perms.map(p=>Uint16Array.from({length:65536},(_,w)=>image(w,p)));maps.push(Uint16Array.from({length:65536},(_,w)=>65535^w));
let bonds=[];for(let i=0;i<16;i++)for(let j=i+1;j<16;j++){let dx=Math.abs((i%4)-(j%4)),dy=Math.abs((i>>2)-(j>>2));dx=Math.min(dx,4-dx);dy=Math.min(dy,4-dy);if(dx+dy===1)bonds.push([i,j,20]);if(dx===1&&dy===1)bonds.push([i,j,16])}
function calc(label,r){
let neg=label==="B"?4:-1,visited=new Uint8Array(65536),v=Array(65536).fill(0n),reps=[],norm=[],conflict=0,checks=0;
for(let w of words){if(visited[w])continue;let sign=new Map([[w,1]]),queue=[w],bad=false;for(let k=0;k<queue.length;k++){let z=queue[k],s=sign.get(z);for(let i=0;i<maps.length;i++){let u=maps[i][z],a=i===neg?-s:s;if(sign.has(u)){if(sign.get(u)!==a)bad=true}else{sign.set(u,a);queue.push(u)}}}for(let z of queue)visited[z]=1;if(bad){conflict+=queue.length;continue}let a=BigInt(q[label].q[reps.length]);reps.push(w);norm.push(queue.length);for(let [z,s] of sign)v[z]=BigInt(s)*a}
if(reps.join()!==r.rep.join()||norm.join()!==r.norm.join())throw Error("orbit");
let h=Array(65536).fill(0n),N=0n,H=0n,K=0n,links=0;
for(let w of words){for(let i=0;i<maps.length;i++){if(v[maps[i][w]]!==(i===neg?-v[w]:v[w]))throw Error("char");checks++}
let s2=8n*v[w];for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)if(((w>>i)^(w>>j))&1)s2+=v[w^(1<<i)^(1<<j)];if(s2)throw Error("singlet");
let a=0n;for(let [i,j,c]of bonds){if(((w>>i)^(w>>j))&1){a+=BigInt(c)*(2n*v[w^(1<<i)^(1<<j)]-v[w]);links++}else a+=BigInt(c)*v[w]}h[w]=a;N+=v[w]**2n;H+=a*v[w];K+=a*a}
if(N!==BigInt(q[label].N)||H!==BigInt(q[label].H))throw Error("prior");
let P=10n**12n,F=10n**15n,p=label==="A"?-9797000000000n:-9776000000000n,V=N*K-H*H;
let fl=(n,d)=>n<0n?-((-n+d-1n)/d):n/d,ce=(n,d)=>-fl(-n,d);
// independent Temple expression via common denominator mu and variance.
let D=80n*N,dd=p*D-P*H;if(dd<=0n||V<0n)throw Error("pole");let num=H*dd-P*V,den=D*dd;
let tL=fl(F*num,den),tU=ce(F*H,D);
let oldL=(label==="A"?-10046000000000n:-9797000000000n)*1000n,oldU=(label==="A"?-10035580926978n:-9786837997387n)*1000n,L=tL>oldL?tL:oldL,U=tU<oldU?tU:oldU;
return {v,h,row:{N,H,K,V,tL,tU,L,U,width:U-L,oldWidth:oldU-oldL,gain:L-oldL,upperGain:oldU-U,conflict,reps:reps.length,checks,links,variance:Number(V)/Number(D*D)}}
}
let a=calc("A",ar),b=calc("B",br),cross=0n,crossH=0n;for(let w of words){cross+=a.v[w]*b.v[w];crossH+=a.v[w]*b.h[w]}if(cross||crossH)throw Error("cross");
let gap=[b.row.L-a.row.U,b.row.U-a.row.L],width=gap[1]-gap[0],old=20581075635000n;let next=-9776000000000000n-b.row.U;
return JSON.parse(JSON.stringify({words:words.length,NN:bonds.filter(x=>x[2]===20).length,NNN:bonds.filter(x=>x[2]===16).length,rows:[a.row,b.row],cross,crossH,gap,width,old,gain:old-width,next},(_,x)=>typeof x==="bigint"?String(x):x))
}
const fs=require('fs');console.log(JSON.stringify(audit(...process.argv.slice(2,5).map(p=>JSON.parse(fs.readFileSync(p)))),null,2));