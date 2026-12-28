function independently(donor, author, prior){
const bits=(x)=>x.toString(2).replace(/0/g,'').length;
const comb=[];function visit(k,left,x){if(!left){comb.push(x);return}for(let i=k;i<=16-left;i++)visit(i+1,left-1,x+2**i)}visit(0,8,0);comb.sort((a,b)=>a-b);
const q=donor.q.map(BigInt),idx=new Map(comb.map((x,i)=>[x,i]));
if(q.length!==comb.length||q.length!==12870)throw Error("basis");
const edges=[];let adj=Array.from({length:16},()=>Array(16).fill(false));for(let y=0;y<4;y++)for(let x=0;x<4;x++){let i=4*y+x;for(let j of [4*y+(x+1)%4,4*((y+1)%4)+x]){edges.push([i,j]);adj[i][j]=adj[j][i]=true}}
if(edges.length!==32||new Set(edges.map(e=>e.slice().sort((a,b)=>a-b).join(','))).size!==32)throw Error("edges");
const cb=Array.from({length:16},(_,i)=>((i%4+Math.floor(i/4))&1)?2**i:0).reduce((a,b)=>a+b,0);
const p=comb.map((x,i)=>bits(x&cb)%2?-q[i]:q[i]);const Ha=p.map(x=>-32n*x);let L=0;
for(let i=0;i<comb.length;i++){let x=comb[i];for(let [a,b]of edges){let flip=(x>>>a&1)!==(x>>>b&1),y=flip?x^(2**a+2**b):x;let j=idx.get(y);if(j===undefined)throw Error("index");Ha[j]+=2n*p[i];L+=+flip}}
let N=0n,H=0n,K=0n;const mismatch=Array.from({length:16},()=>Array(16).fill(0n));
for(let [i,x]of comb.entries()){let z=p[i]*p[i];N+=z;H+=p[i]*Ha[i];K+=Ha[i]*Ha[i];for(let a=0;a<16;a++)for(let b=a+1;b<16;b++)if((x>>>a&1)!==(x>>>b&1))mismatch[a][b]+=z}
if(String(N)!==prior.Z||String(H)!==prior.H||String(K)!==prior.K||String(L)!==String(prior.links))throw Error("prior moments");
const cov=Array.from({length:16},(_,a)=>Array.from({length:16},(_,b)=>a===b?N:N-2n*mismatch[Math.min(a,b)][Math.max(a,b)]));
const gray=[0,1,3,2],g=Array.from({length:16},(_,i)=>gray[i%4]+4*gray[Math.floor(i/4)]),ginv=g.map((_,i)=>g.indexOf(i));
let pairChecks=0;for(let a=0;a<16;a++)for(let b=a+1;b<16;b++){if(adj[a][b]!== (bits(g[a]^g[b])===1))throw Error("cube");pairChecks++}
const perms=[];function perm(a,b){if(!b.length){perms.push(a);return}for(let x of b)perm(a.concat(x),b.filter(y=>y!==x))}perm([],[0,1,2,3]);
let auto=new Set(),autoChecks=0;for(let v=0;v<16;v++)for(let a of perms){let f=g.map(x=>ginv[a.reduce((s,i,j)=>s+(((x>>>i)&1)<<j),0)^v]);let key=f.join(',');if(auto.has(key))throw Error("duplicate automorphism");auto.add(key);for(let i=0;i<16;i++)for(let j=i+1;j<16;j++){if(adj[i][j]!==adj[f[i]][f[j]])throw Error("automorphism");autoChecks++}}
const profiles=Array.from({length:16},(_,k)=>g.map(x=>bits(x&k)%2?-1:1));
let gramChecks=0;for(let i=0;i<16;i++)for(let j=0;j<16;j++){if(profiles[i].reduce((a,x,k)=>a+x*profiles[j][k],0)!==(i===j?16:0))throw Error("Walsh gram");gramChecks++}
if(profiles[15].some((x,i)=>x!==(((cb>>>i)&1)?-1:1)))throw Error("checkerboard");
let raw=profiles.map(a=>a.reduce((s,x,i)=>s+a.reduce((s,y,j)=>s+BigInt(x*y)*cov[i][j],0n),0n));
let raw2=profiles.map(a=>{let mask=a.reduce((m,x,i)=>m+(x===-1?2**i:0),0);let z=0n;for(let [i,x] of comb.entries()){let magnet=a.reduce((s,v)=>s-v,0)+2*(8-2*bits(mask&x));z+=BigInt(magnet*magnet)*p[i]*p[i]}return z});
if(raw.some((x,i)=>x!==raw2[i]))throw Error("direct compare");
const S=10n**30n,T=10n**12n,beta=-42599539490656n,delta=beta*N-T*H,V=N*K-H*H;
if(delta<=0n||V<0n)throw Error("fidelity");
const target=2n*V*T*T*S*S,den=delta*delta;
let hi=1n;while(hi*hi*den<=target)hi*=2n;let lo=0n;while(hi-lo>1n){let m=(hi+lo)/2n;if(m*m*den>target)hi=m;else lo=m}
const err=hi,eps=err*512n; if(err!==BigInt(author.error))throw Error("error root");
const floor=(a,b)=>{let q=a/b;return a<0n&&a%b!==0n?q-1n:q},ceil=(a,b)=>-floor(-a,b);
let rows=raw.map((x,k)=>({k,weight:bits(k),raw:String(x),F:(k===0?[0n,0n]:[floor(x*S,N)-eps,ceil(x*S,N)+eps]).map(String)}));
let clusters=[];for(let w=0;w<=4;w++){let a=rows.filter(x=>x.weight===w),l=a.map(x=>BigInt(x.F[0])).reduce((z,v)=>z>v?z:v),h=a.map(x=>BigInt(x.F[1])).reduce((z,v)=>z<v?z:v);if(l>h)throw Error("empty");clusters.push({w,multiplicity:a.length,F:[l,h].map(String),eigen:[floor(l,16n),ceil(h,16n)].map(String)})}
let best=BigInt(clusters[4].F[0]),second=clusters.slice(0,4).map(x=>BigInt(x.F[1])).reduce((a,b)=>a>b?a:b),ratio=floor(best*S,second);
const control=profiles.map(p=>{let z=0;for(let y=0;y<4;y++)for(let x of [0,2])z+=(p[4*y+x]-p[4*y+x+1])**2;return z});
const depthThresholds=[];for(let k=1;k<=16;k++){let dp=Array(17).fill(-Infinity);dp[0]=0;for(let j=1;j<=16;j++)for(let n=1;n<=Math.min(j,k);n++)dp[j]=Math.max(dp[j],dp[j-n]+n*n);depthThresholds.push({k,bound:dp[16],excluded:best>BigInt(dp[16])*S})}
const ans={states:comb.length,links:L,N:String(N),H:String(H),K:String(K),error:String(err),cov:cov.map(x=>x.map(String)),rows,clusters,secondUpper:String(second),ratioLower:String(ratio),control,primary:[best>=90n*S,best>88n*S,best>=2n*second],depthThresholds};
for(let [k,v] of Object.entries(ans))if(JSON.stringify(v)!==JSON.stringify(author[k]))throw Error("mismatch "+k);
return {ans,checks:{pairChecks,auto: auto.size,autoChecks,gramChecks,covEntries:256,rawWalsh:16,fullScatter:edges.length*comb.length,denom:delta.toString(),varianceNumerator:V.toString(),independentRootStrict:(err*err*den>target&&(err-1n)**2n*den<=target)}}}
const fs=require('fs'); const [d,a,p]=process.argv.slice(2).map(x=>JSON.parse(fs.readFileSync(x,'utf8'))); console.log(JSON.stringify(independently(d,a,p),null,2));
