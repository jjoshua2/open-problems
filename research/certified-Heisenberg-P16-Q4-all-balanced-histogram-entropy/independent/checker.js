function audit(donor){
const S=10n**18n,down=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),up=(a,b)=>-down(-a,b),sqrt=n=>{let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(b-a>1n){let m=(a+b)>>1n;if(m*m>n)b=m;else a=m}return a},rootUp=(a,b)=>{let v=sqrt(a/b);return v*v*b===a?v:v+1n},clip=v=>v<0n?0n:v>S?S:v,pc=w=>{let a=0;while(w){w&=w-1;a++}return a},words=[];for(let w=0;w<65536;w++)if(pc(w)===8)words.push(w);let ix=new Int32Array(65536).fill(-1);words.forEach((w,i)=>ix[w]=i);
let q=donor.q.map(BigInt),Z=q.reduce((s,v)=>s+v*v,0n),edges=[];for(let a=0;a<16;a++)for(let b=a+1;b<16;b++){let x=Math.abs((a%4)-(b%4)),y=Math.abs((a>>2)-(b>>2));if((y===0&&(x===1||x===3))||(x===0&&(y===1||y===3)))edges.push([a,b])}
if(edges.length!==32)throw Error('edges');let h=Array(q.length).fill(0n),links=0;
for(let [i,w]of words.entries()){let diag=32;for(let [a,b]of edges){if(((w>>a)^(w>>b))&1){diag-=2;h[ix[w^(1<<a)^(1<<b)]]-=2n*q[i];links++}}h[i]+=BigInt(diag)*q[i]}
let H=q.reduce((s,v,i)=>s+v*h[i],0n),K=h.reduce((s,v)=>s+v*v,0n),dist=-42599539490656n*10n**6n*Z-H*S,err=rootUp(2n*(Z*K-H*H)*S**4n,dist*dist);if(dist<=0n||err<=0n)throw Error('pole');
// independently reconstruct cube coordinates from distance to 0 and its neighbors
let adj=Array.from({length:16},()=>[]);for(let[a,b]of edges){adj[a].push(b);adj[b].push(a)}let distances=adj.map((_,i)=>{let d=Array(16).fill(-1),a=[i];d[i]=0;for(let j=0;j<a.length;j++)for(let v of adj[a[j]])if(d[v]<0){d[v]=d[a[j]]+1;a.push(v)}return d});
let maps=[];function permutations(a){if(!a.length)return [[]];return a.flatMap(x=>permutations(a.filter(y=>y!==x)).map(p=>[x,...p]))}
for(let origin=0;origin<16;origin++)for(let n of permutations(adj[origin])){let map=Array.from({length:16},(_,v)=>{let cand=[];for(let w=0;w<16;w++)if(distances[0][v]===distances[origin][w]&&adj[0].every((z,i)=>distances[z][v]===distances[n[i]][w]))cand.push(w);if(cand.length!==1)throw Error('distance rigidity');return cand[0]});if(new Set(map).size!==16||edges.some(([a,b])=>!adj[map[a]].includes(map[b])))throw Error('auto');maps.push(map)}
if(new Set(maps.map(x=>x.join())).size!==384)throw Error('auto count');
let weights=q.map(x=>x*x),id=new Int32Array(65536).fill(-1),rows=[];
function hist(w){let a=Array(9).fill(0n);for(let i=0;i<words.length;i++)a[pc(w&words[i])]+=weights[i];return a}
function interval(bins){let p=[],pur=0n;for(let s=0;s<=4;s++){let k=BigInt(2*s+1),num=k*(bins[4+s]+bins[4-s]-(s<4?bins[5+s]+bins[3-s]:0n)),e=2n*k*err,l=clip(down(num*S,2n*Z)-e),u=clip(up(num*S,2n*Z)+e);p.push([l,u]);pur+=up(u*u,k*S)}
let v=bins.reduce((a,b,i)=>a+BigInt(3*(i-4)**2)*b,0n),ml=down(v*S,Z)-48n*err,mu=up(v*S,Z)+48n*err,ev=[0n,2n,6n,12n,20n],verts=[];for(let s=0;s<5;s++)if(ev[s]*S>=ml&&ev[s]*S<=mu)verts.push(up(S,BigInt(2*s+1)));for(let t=0;t<5;t++)for(let s=t+1;s<5;s++)for(let m of [ml,mu])if(m>=ev[t]*S&&m<=ev[s]*S){let a=ev[s]*S-m,b=m-ev[t]*S,den=(ev[s]-ev[t])*S,k=BigInt(2*s+1),l=BigInt(2*t+1);verts.push(up(S*(a*a*k+b*b*l),den*den*k*l))}let cap=verts.reduce((a,b)=>a>b?a:b);
return{p,purityCap:clip(pur),entropyLower:S-clip(pur),moment:[ml,mu],momentCap:cap,momentEntropyLower:S-cap,verts:verts.length}}
for(let w of words){if(id[w]>=0)continue;let a=new Set;for(let p of maps){let t=0;for(let i=0;i<16;i++)if(w>>i&1)t|=1<<p[i];a.add(t);a.add(t^65535)}if(Math.min(...a)!==w)throw Error('rep');for(let t of a){if(id[t]>=0)throw Error('overlap');id[t]=rows.length}let bins=hist(w);if(bins.reduce((a,b)=>a+b)!==Z)throw Error('norm');rows.push({mask:w,size:a.size,cross:edges.filter(([a,b])=>((w>>a)^(w>>b))&1).length,bins,...interval(bins)})}
let held=[], gray=[0,1,3,2];for(let k=1;k<=4;k++){let mask=0;for(let i=0;i<16;i++)if(pc((gray[i%4]|(gray[i>>2]<<2))&((1<<k)-1))%2===0)mask|=1<<i;
let r=rows[id[mask]],A=[],B=[];for(let i=0;i<16;i++)(mask>>i&1?A:B).push(i);let compress=(w,a)=>a.reduce((s,v,i)=>s|(((w>>v)&1)<<i),0),M=Array.from({length:256},()=>Array(256).fill(0n));for(let[i,w]of words.entries()){let parity=0;for(let j=0;j<16;j++)if(w>>j&1)parity^=((j%4)+(j>>2))&1;M[compress(w,B)][compress(w,A)]=parity? -q[i]:q[i]}
let groups=Array.from({length:9},()=>[]);for(let i=0;i<256;i++)groups[pc(i)].push(i);
let pur=0n; // Gram on complementary B, all ordered
for(let m=0;m<=8;m++)for(let i of groups[m])for(let j of groups[m]){let z=groups[8-m].reduce((s,t)=>s+M[i][t]*M[j][t],0n);pur+=z*z}
// apply A Casimir through explicit S^- S^+ ladder on each B row; physical signs already removed
let cas=v=>v.map((a,b)=>{let m=8-pc(b),tmp=Array(256).fill(0n),out=Array(256).fill(0n),mz=BigInt(m-4);if(m>0)for(let a0 of groups[m])for(let j=0;j<8;j++)if(a0>>j&1)tmp[a0^(1<<j)]+=a[a0];
for(let a0 of groups[m]){let s=mz*(mz-1n)*a[a0];for(let j=0;j<8;j++)if(a0>>j&1)s+=tmp[a0^(1<<j)];out[a0]=s}return out});
let powers=[M];for(let j=0;j<4;j++)powers.push(cas(powers[j]));let casRows=[];for(let s=0;s<5;s++){let e=BigInt(s*(s+1)),D=1n,p=[1n];for(let t=0;t<5;t++)if(t!==s){let et=BigInt(t*(t+1)),b=Array(p.length+1).fill(0n);p.forEach((v,j)=>{b[j]-=et*v;b[j+1]+=v});p=b;D*=e-et}
let P=M.map((a,i)=>a.map((v,j)=>p.reduce((s,x,t)=>s+x*powers[t][i][j],0n))),C=cas(P);if(C.some((a,i)=>a.some((v,j)=>v!==e*P[i][j])))throw Error('Casimir');let n=P.reduce((s,a)=>s+a.reduce((z,v)=>z+v*v,0n),0n),l=clip(down(n*S,D*D*Z)-err),u=clip(up(n*S,D*D*Z)+err);if(l>r.p[s][1]||u<r.p[s][0])throw Error('hist');casRows.push({s,D,n,interval:[l,u]})}
let pL=clip(down(pur*S,Z*Z)-4n*err),pU=clip(up(pur*S,Z*Z)+4n*err);held.push({k,mask,rep:r.mask,cross:r.cross,rawPur:pur,actualEntropy:[S-pU,S-pL],pred:r.entropyLower,moment:r.momentEntropyLower,gain:r.entropyLower-r.momentEntropyLower,predGapUpper:S-pL-r.entropyLower,casRows})}
return JSON.parse(JSON.stringify({Z,H,K,err,automorphisms:maps.length,classes:rows.length,rows,held,links},(k,v)=>typeof v==='bigint'?String(v):v))
}