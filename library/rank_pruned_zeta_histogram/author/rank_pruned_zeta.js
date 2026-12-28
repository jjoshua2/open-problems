function run(q,prior,err,fullCheck=false){
const N=65536,S=10n**18n,rank=new Uint8Array(N),words=[],fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),cl=x=>x<0n?0n:x>S?S:x;
for(let x=1;x<N;x++)rank[x]=rank[x>>1]+(x&1);
for(let x=0;x<N;x++)if(rank[x]===8)words.push(x);if(q.length!==words.length)throw Error("q length");
let ix=new Int32Array(N).fill(-1);words.forEach((x,i)=>ix[x]=i);
let F=Array(N).fill(0n),Z=0n;for(let i=0;i<words.length;i++){let w=q[i]**2n;F[words[i]]=w;Z+=w}
let t0=Date.now(),upOps=0;
for(let bit=1;bit<N;bit*=2)for(let base=0;base<N;base+=bit*2)for(let x=base;x<base+bit;x++)if(rank[x]<8){F[x]+=F[x+bit];upOps++}
if(F[0]!==Z)throw Error("zeta norm");
let choose=Array.from({length:9},(_,i)=>Array.from({length:9},(_,j)=>j===0||j===i?1n:0n));for(let i=1;i<=8;i++)for(let j=1;j<i;j++)choose[i][j]=choose[i-1][j-1]+choose[i-1][j];
let bins=Array.from({length:9},()=>Array(words.length).fill(0n)),D=Array(N).fill(0n),downOps=[],inverseMul=0,inverseSub=0;
for(let j=8;j>=0;j--){let nOps=0;if(j>0&&j<8){D.fill(0n);for(let x=0;x<N;x++)if(rank[x]===j)D[x]=F[x];for(let bit=1;bit<N;bit*=2)for(let base=bit;base<N;base+=bit*2)for(let x=base;x<base+bit;x++)if(rank[x]>j&&rank[x]<=8){D[x]+=D[x-bit];nOps++}}
downOps.push({j,nOps});
for(let i=0;i<words.length;i++){let x=j===0?Z:j===8?F[words[i]]:D[words[i]];for(let k=j+1;k<=8;k++){if(j!==0){x-=choose[k][j]*bins[k][i];inverseMul++;inverseSub++}else{x-=bins[k][i];inverseSub++}}if(x<0n)throw Error("negative bin");bins[j][i]=x}}
let t1=Date.now(),sums=Array(9).fill(0n),maxBits=0;
for(let i=0;i<words.length;i++){let rev=ix[words[i]^65535],sum=0n;for(let j=0;j<=8;j++){let x=bins[j][i];sum+=x;sums[j]+=x;maxBits=Math.max(maxBits,x.toString(2).length);if(x!==bins[8-j][rev])throw Error("complement")}if(sum!==Z)throw Error("norm")};for(let j=0;j<=8;j++)if(sums[j]!==Z*choose[8][j]**2n)throw Error("global census");
function interval(b){let p=[],a=b.map((v,i)=>v+b[8-i]),pur=0n;for(let s=0;s<=4;s++){let num=BigInt(2*s+1)*(a[4+s]-(s===4?0n:a[5+s])),errP=2n*BigInt(2*s+1)*err,l=cl(fl(num*S,2n*Z)-errP),u=cl(ce(num*S,2n*Z)+errP);p.push([l,u]);pur+=ce(u*u,S*BigInt(2*s+1))}
let m=b.reduce((s,v,i)=>s+BigInt(3*(i-4)**2)*v,0n),ml=fl(m*S,Z)-48n*err,mu=ce(m*S,Z)+48n*err,ev=[0n,2n,6n,12n,20n],max=0n,verts=0;
for(let i=0;i<5;i++){let e=ev[i]*S;if(e>=ml&&e<=mu){let z=ce(S,BigInt(2*i+1));if(z>max)max=z;verts++}
for(let j=i+1;j<5;j++)for(let x of [ml,mu])if(x>=ev[i]*S&&x<=ev[j]*S){let den=(ev[j]-ev[i])*S,a=ev[j]*S-x,b=x-ev[i]*S;let z=ce(S*(a*a*BigInt(2*j+1)+b*b*BigInt(2*i+1)),den*den*BigInt(2*i+1)*BigInt(2*j+1));if(z>max)max=z;verts++}}
if(!verts)throw Error("vertices");return{p,purityCap:cl(pur),entropyLower:S-cl(pur),moment:[ml,mu],momentCap:max,momentEntropyLower:S-max,verts}}
let jsonify=x=>JSON.parse(JSON.stringify(x,(k,v)=>typeof v==='bigint'?String(v):v));
for(let r of prior.rows){let i=ix[r.mask],b=bins.map(x=>x[i]),x=jsonify(interval(b));if(JSON.stringify(b.map(String))!==JSON.stringify(r.bins))throw Error("prior bins");for(let k of Object.keys(x))if(JSON.stringify(x[k])!==JSON.stringify(r[k]))throw Error("prior bound "+k)}
let t2=Date.now(),controls=[...new Set([words[0],words[words.length-1],21845,23205,1525,1935,words[1234],words[5678],words[9012]])],weights=q.map(x=>x*x),pc=x=>rank[x],direct=[];
for(let mask of controls){let b=Array(9).fill(0n);for(let i=0;i<words.length;i++)b[pc(words[i]&mask)]+=weights[i];let i=ix[mask];if(b.some((x,j)=>x!==bins[j][i]))throw Error("direct");direct.push({mask,bins:b})}
let t3=Date.now(),bruteStart=Date.now();for(let r of prior.rows){let b=Array(9).fill(0n);for(let i=0;i<words.length;i++)b[pc(words[i]&r.mask)]+=weights[i];if(b.some((x,j)=>x!==bins[j][ix[r.mask]]))throw Error("brute compare")}let bruteEnd=Date.now();
let digest=14695981039346656037n,mod=(1n<<64n)-1n;for(let i=0;i<words.length;i++)for(let j=0;j<=8;j++){let v=bins[j][i];digest=((digest^(v&mod))*1099511628211n)&mod;digest=((digest^(v>>64n))*1099511628211n)&mod}
let fullStart=Date.now(),fullCount=0;
if(fullCheck)for(let i=0;i<words.length;i++){let mask=words[i];if(mask>(mask^65535))continue;let b=Array(9).fill(0n);for(let j=0;j<words.length;j++)b[pc(words[j]&mask)]+=weights[j];if(b.some((x,j)=>x!==bins[j][i]))throw Error("full direct");fullCount++}
let fullMs=Date.now()-fullStart;let opTotal=upOps+downOps.reduce((s,x)=>s+x.nOps,0)+inverseMul+inverseSub;
return jsonify({Z,err,digest:digest.toString(16),fullCount,fullMs,words:words.length,priorRows:prior.rows.length,exactRows:prior.rows.length,direct,sums,maxBits,upOps,downOps,inverseMul,inverseSub,opTotal,naiveFull:words.length**2,naiveOrbits:words.length*prior.rows.length,naiveUnordered:words.length**2/2,logicalBigIntSlots:2*N+9*words.length,qSlots:words.length,weightsSlots:words.length,wall:{transformMs:t1-t0,validationMs:t2-t1,directControlMs:t3-t2,bruteOrbitMs:bruteEnd-bruteStart}})
}
function expand(row){let pc=x=>{let c=0;for(;x;x&=x-1)c++;return c},words=Array.from({length:65536},(_,x)=>x).filter(x=>pc(x)===8),qid=new Int32Array(65536).fill(-1),reps=[],pos=(x,y)=>(x&3)+4*(y&3);for(let w of words){if(qid[w]>=0)continue;let o=new Set;for(let sx of [1,-1])for(let sy of [1,-1])for(let dx=0;dx<4;dx++)for(let dy=0;dy<4;dy++){let z=0;for(let i=0;i<16;i++)if(w>>i&1)z|=1<<pos(sx*(i%4)+dx,sy*(i>>2)+dy);o.add(z);o.add(z^65535)}if(Math.min(...o)!==w)throw Error("orbit");for(let z of o)qid[z]=reps.length;reps.push(w)}if(reps.length!==row.spin.g.q.length)throw Error("q count");return words.map(w=>BigInt(row.spin.g.q[qid[w]]))}
return{run,expand};