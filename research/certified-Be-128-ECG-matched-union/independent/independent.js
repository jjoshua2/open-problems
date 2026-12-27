function independent(inputs){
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
const cache=new Map,prim=(a,b)=>{let {det,J}=inverse(a.map((x,i)=>x+b[i])),N0=root(M**12n,det**3n),trB=0n,trB2=0n;
 for(let i=0;i<4;i++){trB+=b[5*i];for(let j=0;j<4;j++)for(let k=0;k<4;k++)trB2+=b[4*i+j]*b[4*j+k]*J[4*k+i]}
 let E=I(3n*(trB*det-trB2),M*det);
 for(let i=0;i<4;i++)E=sub(E,sc(mul(C,root(det,M*J[5*i])),4n));
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)E=A(E,mul(C,root(det,M*(J[5*i]+J[5*j]-2n*J[4*i+j]))));
 return {G:N0,H:mul(N0,E)}};
function cached(a,b,ga,gb,ka,kb){ // ga,gb are all 4 permutations; cache invariant pair under common permutation.
 let candidates=[];for(let h=0;h<4;h++){let u=ka[h],v=kb[h];candidates.push(u<v?u+'|'+v:v+'|'+u)}
 let k=candidates.sort()[0],x=cache.get(k);if(!x){x=prim(a,b);cache.set(k,x)}return x
}
let results=[],counts=[];
for(let mode of ['full','restricted','union']){
 let group=inputs.filter(x=>x.label.startsWith(mode)),last=group.at(-1),basis=last.basis.map(un),n=basis.length,perms=basis.map(a=>P.map(p=>perm(a,p))),ks=perms.map(q=>q.map(key)),G=Array.from({length:n},()=>Array(n)),H=Array.from({length:n},()=>Array(n)),before=cache.size,terms=0;
 for(let a of basis)inverse(a);
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let g=[0n,0n],h=[0n,0n];
 for(let u=0;u<4;u++)for(let v=0;v<4;v++){let a=perms[i][u],b=perms[j][v],ka=Array.from({length:4},(_,k)=>ks[i][u^k]),kb=Array.from({length:4},(_,k)=>ks[j][v^k]),x=cached(a,b,perms[i],perms[j],ka,kb);let s=sg[u]*sg[v];g=A(g,sc(x.G,s));h=A(h,sc(x.H,s));terms++}
 G[i][j]=G[j][i]=[fl(g[0],4n),ce(g[1],4n)];H[i][j]=H[j][i]=[fl(h[0],4n),ce(h[1],4n)]}
 for(let x of group){let n=x.basis.length;ck(x.scale===1000000&&x.q.length===n&&JSON.stringify(x.basis)===JSON.stringify(last.basis.slice(0,n)),'prefix');let q=x.q.map(BigInt),g=[0n,0n],h=[0n,0n];for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let w=q[i]*q[j]*BigInt(i===j?1:2);g=A(g,sc(G[i][j],w));h=A(h,sc(H[i][j],w))}
 let E=div(h,g),ticks=[String(fl(E[0]*T,S)),String(ce(E[1]*T,S))],coupled=x.basis.filter(a=>[1,3,5,8].some(k=>BigInt(a[k])!==0n)).length;ck(mode!=='restricted'||coupled===0,'ablation');
 results.push({label:x.label,basis:n,coupled,G:g.map(String),H:h.map(String),E:E.map(String),ticks})
 }counts.push({mode,n,terms,newPrimitive:cache.size-before});
}
let full=inputs.find(x=>x.label==='full80'),restricted=inputs.find(x=>x.label==='restricted80'),union=inputs.find(x=>x.label==='union128'),seen=new Set,ordered=[];for(let a of [...restricted.basis,...full.basis]){let k=canonical(un(a));if(!seen.has(k)){seen.add(k);ordered.push(k)}}ck(ordered.length===128&&JSON.stringify(ordered)===JSON.stringify(union.basis.map(a=>canonical(un(a)))),'union order');
for(let n of [1,10]){let a=inputs.find(x=>x.label==='full'+n),b=inputs.find(x=>x.label==='restricted'+n);ck(JSON.stringify(a.basis)===JSON.stringify(b.basis)&&JSON.stringify(a.q)===JSON.stringify(b.q),'common prefix')}
let by=Object.fromEntries(results.map(x=>[x.label,x])),delta=(a,b)=>{let x=a.E.map(BigInt),y=b.E.map(BigInt);return[String(fl((x[0]-y[1])*T,S)),String(ce((x[1]-y[0])*T,S))]},diffs=[1,10,20,30,40,50,60,70,80].map(n=>({rank:n,fullMinusRestricted12:delta(by['full'+n],by['restricted'+n])})),old=I(-3699612280842062848598366957790300047926098269n,253758961093285553359784392248480353852038400n),best=by.union128,improvement=delta({E:old.map(String)},best),unionGain=delta(by.restricted80,best);
return{precision:65,counts,results,diffs,improvement12:improvement,unionGain12:unionGain}
}function pools(inputs){let pairs=[];for(let i=0;i<4;i++)for(let j=i;j<4;j++)pairs.push([i,j]);let P=[[0,1,2,3],[1,0,2,3],[0,1,3,2],[1,0,3,2]],un=a=>{let m=Array(16);for(let i=0;i<10;i++){let [k,l]=pairs[i];m[k*4+l]=m[l*4+k]=a[i]}return m},can=a=>{let m=un(a);return P.map(p=>pairs.map(([i,j])=>m[4*p[i]+p[j]]).join(',')).sort()[0]};
function pool(restrict){let rng=924163>>>0,rand=()=>{rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return(rng>>>0)/4294967296},pick=a=>a[Math.floor(rand()*a.length)],seen=new Set;
function add(a){a=a.map(x=>Math.round(x*1e6));if(restrict)for(let j of [1,3,5,8])a[j]=0;let m=un(a).map(BigInt),prev=1n;for(let k=0;k<4;k++){let p=m[5*k];if(p<=0n)return;for(let i=k+1;i<4;i++)for(let j=k+1;j<4;j++){let z=m[4*i+j]*p-m[4*i+k]*m[4*k+j];if(z%prev!==0n)throw Error('det');m[4*i+j]=z/prev}prev=p}seen.add(can(a))}
let core=[.6,1,1.8,3.1,5.4,9.3,16.2,28,48.6,84,145.8,250,437.4],val=[.018,.03,.045,.075,.135,.225,.405,.675,1.215,2.2];
for(let a of [1.8,5.4,16.2,48.6,145.8])for(let b of [1.8,5.4,16.2,48.6,145.8])for(let d of [.045,.135,.405,1.215])for(let e of [.045,.135,.405,1.215])add([a,0,0,0,d,0,0,b,0,e]);
for(let k=0;k<2600;k++){let d=[pick(core),pick(val),pick(core),pick(val)].map(v=>v*Math.exp((rand()-.5)*.8));if(k%5===0)d=[Math.exp(-.3+rand()*6.4),Math.exp(-4.5+rand()*5.4),Math.exp(-.3+rand()*6.4),Math.exp(-4.5+rand()*5.4)];let a=pairs.map(([i,j])=>i===j?d[i]:(rand()-.33)*.65*Math.sqrt(d[i]*d[j]));if(k%3===0)a[1]=a[3]=a[5]=a[8]=0;if(k%4===0)a[2]=0;if(k%5===0)a[6]=0;add(a)}
let mode=restrict?'restricted':'full',last=inputs.find(x=>x.label===mode+'80'),pass=last.basis.every(a=>seen.has(can(a.map(Number))));return{mode,candidates:seen.size,selectedInPool:pass}}
return[pool(false),pool(true)]}
if(typeof require!=='undefined'){let x=JSON.parse(require('fs').readFileSync(process.argv[2],'utf8'));console.log(JSON.stringify({proof:independent(x),pools:pools(x)},null,2))}