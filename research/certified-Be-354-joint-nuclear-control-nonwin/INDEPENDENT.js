function independent354(inputs,prior,auth){
const S=10n**65n,M=1000000n,T=10n**12n,fl=(n,d)=>n/d-(n<0n&&n%d?1n:0n),ce=(n,d)=>-fl(-n,d),I=(n,d=1n)=>[fl(n*S,d),ce(n*S,d)],A=(x,y)=>[x[0]+y[0],x[1]+y[1]],N=x=>[-x[1],-x[0]],sub=(x,y)=>A(x,N(y)),sc=(x,n)=>n>=0n?[x[0]*n,x[1]*n]:[x[1]*n,x[0]*n],mul=(x,y)=>{let v=[x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]].sort((a,b)=>a<b?-1:a>b?1:0);return[fl(v[0],S),ce(v[3],S)]},div=(x,y)=>{ck(y[0]>0n,'div');return mul(x,[fl(S*S,y[1]),ce(S*S,y[0])])};
function ck(x,m){if(!x)throw Error(m)}
function isqrt(n){if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let b=(a+n/a)/2n;if(b>=a)return a;a=b}}
function root(n,d){ck(n>=0n&&d>0n,'root');let r=isqrt(n*S*S/d);return[r,r*r*d===n*S*S?r:r+1n]}
function atan(q,k){let s=[0n,0n];for(let i=0;i<k;i++){let v=I(1n,BigInt(2*i+1)*q**BigInt(2*i+1));s=A(s,i%2?N(v):v)}let rem=I(1n,BigInt(2*k+1)*q**BigInt(2*k+1));return k%2?[s[0]-rem[1],s[1]]:[s[0],s[1]+rem[1]]}
let pi=sub(sc(atan(5n,112),16n),sc(atan(239n,32),4n)),piR=[isqrt(pi[0]*S),isqrt(pi[1]*S)+1n],C=div(I(2n),piR);
let pairs=[];for(let i=0;i<4;i++)for(let j=i;j<4;j++)pairs.push([i,j]);let P=[[0,1,2,3],[1,0,2,3],[0,1,3,2],[1,0,3,2]],sg=[1n,-1n,-1n,1n],un=a=>{let r=Array(16);for(let k=0;k<10;k++){let [i,j]=pairs[k];r[4*i+j]=r[4*j+i]=BigInt(a[k])}return r},perm=(a,p)=>Array.from({length:16},(_,i)=>a[4*p[i>>2]+p[i&3]]),key=a=>a.join(','),canonical=a=>P.map(p=>key(perm(a,p))).sort()[0];
function inverse(A){let W=Array.from({length:4},(_,i)=>Array.from({length:8},(_,j)=>j<4?A[i*4+j]:BigInt(j-4===i))),prev=1n;
 for(let k=0;k<4;k++){let p=W[k][k];ck(p>0n,'SPD');for(let i=0;i<4;i++)if(i!==k){let x=W[i][k];for(let j=0;j<8;j++)if(j!==k){let r=p*W[i][j]-x*W[k][j];ck(r%prev===0n,'fraction free');W[i][j]=r/prev}W[i][k]=0n}prev=p}
 let J=W.flatMap(r=>r.slice(4));for(let i=0;i<4;i++)for(let j=0;j<4;j++){ck(W[i][j]===(i===j?prev:0n),'reduction');let z=0n;for(let k=0;k<4;k++)z+=A[4*i+k]*J[4*k+j];ck(z===(i===j?prev:0n),'inverse')}
 return {det:prev,J}}
let primCount=0;const cache=new Map,prim=(a,b)=>{let {det,J}=inverse(a.map((x,i)=>x+b[i])),N0=root(M**12n,det**3n),trB=0n,trB2=0n;
 for(let i=0;i<4;i++){trB+=b[5*i];for(let j=0;j<4;j++)for(let k=0;k<4;k++)trB2+=b[4*i+j]*b[4*j+k]*J[4*k+i]}
 let E=I(3n*(trB*det-trB2),M*det);
 for(let i=0;i<4;i++)E=sub(E,sc(mul(C,root(det,M*J[5*i])),4n));
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)E=A(E,mul(C,root(det,M*(J[5*i]+J[5*j]-2n*J[4*i+j]))));
 return {G:N0,H:mul(N0,E)}};
function cached(a,b,ga,gb,ka,kb){ // ga,gb are all 4 permutations; cache invariant pair under common permutation.
 let candidates=[];for(let h=0;h<4;h++){let u=ka[h],v=kb[h];candidates.push(u<v?u+'|'+v:v+'|'+u)}
 let k=candidates.sort()[0],x=cache.get(k);if(!x){x=prim(a,b);cache.set(k,x);primCount++}return x
}
let results=[],counts=[],seed=inputs.find(x=>x.label==='joint274'),old=prior.find(x=>x.label==='hybrid274'),seedG=null,seedH=null;ck(JSON.stringify(seed.basis)===JSON.stringify(old.basis)&&JSON.stringify(seed.q)===JSON.stringify(old.q),'prior seed');
for(let mode of ['joint','ablation']){
 let group=inputs.filter(x=>x.label.startsWith(mode)),last=group.at(-1),basis=last.basis.map(un),n=basis.length,perms=basis.map(a=>P.map(p=>perm(a,p))),ks=perms.map(q=>q.map(key)),G=Array.from({length:n},()=>Array(n)),H=Array.from({length:n},()=>Array(n)),before=primCount,terms=0,reused=0;
 ck(JSON.stringify(last.basis.slice(0,274))===JSON.stringify(seed.basis),'seed prefix');for(let a of basis)inverse(a);
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){if(seedG&&i<274){G[i][j]=G[j][i]=seedG[i][j];H[i][j]=H[j][i]=seedH[i][j];reused++;continue}cache.clear();let g=[0n,0n],h=[0n,0n];
 for(let u=0;u<4;u++)for(let v=0;v<4;v++){let a=perms[i][u],b=perms[j][v],ka=Array.from({length:4},(_,k)=>ks[i][u^k]),kb=Array.from({length:4},(_,k)=>ks[j][v^k]),x=cached(a,b,perms[i],perms[j],ka,kb);let s=sg[u]*sg[v];g=A(g,sc(x.G,s));h=A(h,sc(x.H,s));terms++}
 G[i][j]=G[j][i]=[fl(g[0],4n),ce(g[1],4n)];H[i][j]=H[j][i]=[fl(h[0],4n),ce(h[1],4n)]}
 if(mode==='joint'){seedG=G.slice(0,274).map(r=>r.slice(0,274));seedH=H.slice(0,274).map(r=>r.slice(0,274))}
 for(let x of group){let n=x.basis.length;ck(x.scale===1000000&&x.q.length===n&&JSON.stringify(x.basis)===JSON.stringify(last.basis.slice(0,n)),'prefix');let q=x.q.map(BigInt),g=[0n,0n],h=[0n,0n];for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let w=q[i]*q[j]*BigInt(i===j?1:2);g=A(g,sc(G[i][j],w));h=A(h,sc(H[i][j],w))}
 let E=div(h,g),ticks=[String(fl(E[0]*T,S)),String(ce(E[1]*T,S))],coupled=x.basis.filter(a=>[1,3,5,8].some(k=>BigInt(a[k])!==0n)).length;ck(mode!=='restricted'||coupled===0,'ablation');
 results.push({label:x.label,basis:n,coupled,G:g.map(String),H:h.map(String),E:E.map(String),ticks})
 }counts.push({mode,n,terms,newPrimitive:primCount-before,reused});
}

let by=Object.fromEntries(results.map(x=>[x.label,x])),delta=(a,b)=>{let x=a.E.map(BigInt),y=b.E.map(BigInt);return[String(fl((x[0]-y[1])*T,S)),String(ce((x[1]-y[0])*T,S))]},diffs=[294,324,354].map(n=>({rank:n,ablationMinusJoint12:delta(by['ablation'+n],by['joint'+n])})),gain=delta(by.joint274,by.ablation354),allGains=Object.fromEntries(results.map(x=>[x.label,delta(by.joint274,x)]));
let intersections=0;for(let i=0;i<results.length;i++){let a=results[i],b=auth.results[i];ck(a.label===b.label&&JSON.stringify(a.ticks)===JSON.stringify(b.ticks)&&a.coupled===b.coupled,'ticks');for(let k of ['G','H','E']){let x=a[k].map(BigInt),y=b[k].map(z=>BigInt(z)*10n**5n);ck(x[0]<=y[1]&&y[0]<=x[1],'intersection');intersections++}}
ck(JSON.stringify(gain)===JSON.stringify(auth.improvement12)&&JSON.stringify(diffs)===JSON.stringify(auth.diffs)&&JSON.stringify(allGains)===JSON.stringify(auth.allGains12),'gains');
return{precision:65,counts,results,diffs,gain,allGains,intersections}
}function pool354(prior,inputs,receipts,auth){
const pairs=[];for(let i=0;i<4;i++)for(let j=i;j<4;j++)pairs.push([i,j]);let P=[[0,1,2,3],[1,0,2,3],[0,1,3,2],[1,0,3,2]],un=a=>{let m=Array(16);pairs.forEach(([i,j],k)=>m[4*i+j]=m[4*j+i]=a[k]);return m},per=(a,p)=>{let m=un(a);return pairs.map(([i,j])=>m[4*p[i]+p[j]])},can=a=>P.map(p=>per(a,p).join(',')).sort()[0],seed=prior.find(x=>x.label==='hybrid274').basis.map(a=>a.map(Number)),di=[0,4,7,9],off=[[0,1,1],[0,2,2],[0,3,3],[1,2,5],[1,3,6],[2,3,8]],co=[25000,75000,200000,600000,2000000,6000000,20000000,60000000],nu=[25000,100000,400000,1500000,5000000,15000000,50000000,150000000,500000000,1500000000,5000000000],joint=[50000,200000,800000,3000000,12000000,48000000,192000000];
function det(a){let m=un(a).map(BigInt),last=1n;for(let k=0;k<4;k++){let p=m[5*k];if(p<=0n)return 0n;for(let i=k+1;i<4;i++)for(let j=k+1;j<4;j++){let z=m[4*i+j]*p-m[4*i+k]*m[4*k+j];if(z%last!==0n)throw Error('det');m[4*i+j]=z/last}last=p}return last}
function norm(a){let z=0;for(let k=0;k<4;k++){let b=per(a,P[k]),d=det(a.map((v,i)=>v+b[i]));if(!d)throw Error('sum SPD');let x=Number(d)/1e24;z+=(k===0||k===3?1:-1)*x**(-1.5)}return z}


let raw=inputs[0],ids=Array.from({length:60},(_,i)=>214+i).concat(seed.slice(0,214).map((a,i)=>({i,v:Math.abs(Number(raw.q[i]))*Math.sqrt(norm(a))})).sort((a,b)=>b.v-a.v||a.i-b.i).slice(0,20).map(x=>x.i));if(JSON.stringify(ids)!==JSON.stringify(auth.sourceIds))throw Error('source IDs');let records=[],commonKeys=null,jointKeysRef=null;
for(let mode of ['joint','ablation']){
 let cand=seed.slice(),tags=Array(274).fill('seed'),seen=new Set(seed.map(can)),counts={seed:274},rng=970331>>>0,rand=()=>{rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return(rng>>>0)/4294967296},pick=a=>a[Math.floor(rand()*a.length)],draws=0,screen=0,rawStructured=new Set;
 function add(a,tag){let k=can(a);if(seen.has(k)||!det(a))return false;screen++;if(!(norm(a)>1e-24))return false;seen.add(k);cand.push(a);tags.push(tag);counts[tag]=(counts[tag]||0)+1;return true}
 function mutation(){let a=pick(seed).map(x=>x/1e6),b=a.slice(),s=[Math.exp((rand()-.5)*1.3),Math.exp((rand()-.5)*1.7),Math.exp((rand()-.5)*1.3),Math.exp((rand()-.5)*1.7)];for(let i=0;i<4;i++)b[di[i]]*=s[i];for(let [i,j,p]of off)b[p]=a[p]*Math.sqrt(s[i]*s[j])+(rand()-.5)*.28*Math.sqrt(b[di[i]]*b[di[j]]);draws++;return b.map(x=>Math.round(x*1e6))}
 for(let a of ids.map(i=>seed[i])){for(let [i,j,k]of off.filter(([i,j])=>i<2&&j>=2))for(let z of co){let b=a.slice();b[di[i]]+=z;b[di[j]]+=z;b[k]-=z;rawStructured.add(can(b));add(b,'pair')}for(let i=0;i<4;i++)for(let z of nu){let b=a.slice();b[di[i]]+=z;rawStructured.add(can(b));add(b,'nuclear')}}
 for(let k=0;k<1000;k++)add(mutation(),'common-mutation');let commonN=cand.length;
 for(let a of ids.map(i=>seed[i]))for(let [i,j]of off.filter(([i,j])=>i<2&&j>=2))for(let z of joint){let b=a.slice();b[di[i]]+=z;b[di[j]]+=z;rawStructured.add(can(b));add(b,'joint-nuclear')}
 let jointN=cand.length-commonN,jointKeys=new Set(cand.slice(commonN).map(can));
 if(mode==='joint'){commonKeys=cand.slice(0,commonN).map(can);jointKeysRef=[...jointKeys]}else{if(JSON.stringify(commonKeys)!==JSON.stringify(cand.slice(0,commonN).map(can))||JSON.stringify(jointKeysRef)!==JSON.stringify([...jointKeys]))throw Error('common/joint keys');cand.length=commonN;tags.length=commonN;seen=new Set(cand.map(can));delete counts['joint-nuclear'];while(cand.length<commonN+jointN){let b=mutation();if(!jointKeys.has(can(b)))add(b,'replacement-mutation');if(draws>41000)throw Error('cap')}}
 let N=cand.length,evals=214+screen+355*N,opp=80*N-(274+353)*80/2,r=receipts[mode],x=inputs.find(x=>x.label===mode+'354'),t=auth.arms.find(x=>x.mode===mode);if(N!==auth.N||commonN!==auth.commonN||jointN!==auth.jointN||rawStructured.size!==auth.structuredKeys||evals!==r.evals||evals!==t.evals||r.gradEvals!==t.gradEvals||r.gradEvals>opp)throw Error('pool/budget');
 let sel=r.last.sel;if(sel.length!==354||new Set(sel).size!==356-2)throw Error('rank');for(let i=0;i<354;i++){let k=sel[i];if(i<274&&k!==i)throw Error('prefix');if(JSON.stringify(cand[k].map(String))!==JSON.stringify(x.basis[i])||tags[k]!==r.tags[i])throw Error('membership '+i)}
 for(let rank of [294,324,354]){let a=inputs.find(x=>x.label===mode+rank),q=r.out.find(x=>x.k===rank);if(JSON.stringify(q.q.map(v=>String(Math.round(v*1e12))))!==JSON.stringify(a.q)||JSON.stringify(q.sel)!==JSON.stringify(sel.slice(0,rank)))throw Error('checkpoint')}
 let structured=0,selectedCounts={};for(let w of t.selected){let i=w.rank-1;if(tags[sel[i]]!==w.tag)throw Error('tag');selectedCounts[w.tag]=(selectedCounts[w.tag]||0)+1;if(!['pair','nuclear','joint-nuclear'].includes(w.tag))continue;if(!ids.includes(w.index))throw Error('source');let b=seed[w.index].map(BigInt),z=BigInt(w.b);if(w.tag==='pair'){if(!co.map(BigInt).includes(z)||!(w.i<2&&w.j>=2))throw Error('pair');let k=off.find(([i,j])=>i===w.i&&j===w.j)[2];b[di[w.i]]+=z;b[di[w.j]]+=z;b[k]-=z}else if(w.tag==='nuclear'){if(!nu.map(BigInt).includes(z))throw Error('nuclear');b[di[w.i]]+=z}else{if(!joint.map(BigInt).includes(z)||!(w.i<2&&w.j>=2))throw Error('joint');b[di[w.i]]+=z;b[di[w.j]]+=z}if(b.join(',')!==x.basis[i].join(','))throw Error('rank update');structured++}
 for(let k in selectedCounts)if(selectedCounts[k]!==t.selectedCounts[k])throw Error('selected counts');records.push({mode,N,commonN,jointN,counts,draws,screen,evals,opp,gradEvals:r.gradEvals,selectedCounts,structured,checkpoints:3,rawStructured:rawStructured.size})
}
return{sourceIds:ids,records,commonIdentical:true,noReplacementJointOverlap:true}
}
if(typeof require!=='undefined'){let fs=require('fs'),r=p=>JSON.parse(fs.readFileSync(p,'utf8')),inputs=r(process.argv[2]),prior=r(process.argv[3]),rows=r(process.argv[4]),receipts={joint:r(process.argv[5]),ablation:r(process.argv[6])},pool=r(process.argv[7]);console.log(JSON.stringify({proof:independent354(inputs,prior,rows),pool:pool354(prior,inputs,receipts,pool)},null,2))}