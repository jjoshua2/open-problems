// Node stdlib. Usage node verify.js [X.json]; optional X checks frozen dyadic proposal.
const fs=require('fs'),notify=x=>console.error(JSON.stringify(x));
function run(frozenX=null){
const st=Date.now(),U=-12757075488461n,E12=-12756075488461n,den=10n**60n,E=E12*10n**48n,cut=-105n*10n**59n,rootLo=1801937735804838252472204639014n,rootHi=rootLo+1n,S0=10n**30n;
const poly=x=>x*x*x-x*x*S0-2n*x*S0*S0+S0*S0*S0;if(poly(rootLo)>=0n||poly(rootHi)<=0n||rootLo<1732050807568877293527446341505n||rootHi>=2n*S0)throw Error('root branch');
let a=rootLo,b=rootHi,l=[2n*den,a*S0,a*a-2n*den,a*a-b*S0-den],u=[2n*den,b*S0,b*b-2n*den,b*b-a*S0-den];
// T orbital −2cos(π k/7), reflect k and anti-symmetric cosine.
let el=[],eu=[];for(let k=0;k<14;k++){let j=Math.min(k,14-k),sg=j<=3?-1:1,i=j<=3?j:7-j;el.push(sg<0?-u[i]:l[i]);eu.push(sg<0?-l[i]:u[i])}
const bitcount=x=>{let n=0;for(;x;x&=x-1)n++;return n};
let masks=[],mom=[],tl=[],tu=[],ix=new Map();for(let m=0;m<1<<14;m++)if(bitcount(m)===4){let sum=0,lo=0n,hi=0n;for(let k=0;k<14;k++)if(m>>k&1){sum+=k;lo+=el[k];hi+=eu[k]}ix.set(m,masks.length);masks.push(m);mom.push(sum%14);tl.push(lo);tu.push(hi)}
if(masks.length!==1001)throw Error('mask census');
const key=(a,b)=>a*16384+b,decode=k=>[Math.floor(k/16384),k%16384];
let P=[],counts=Array(14).fill(0),minQ=null;
for(let i=0;i<masks.length;i++){if(Date.now()-st>650000)throw Error('time');for(let j=0;j<masks.length;j++){let k=(mom[i]+mom[j])%14;counts[k]++;if(k!==0)continue;let lo=tl[i]+tl[j],hi=tu[i]+tu[j];if(lo<cut&&hi>=cut)throw Error('ambiguous cutoff');let x=key(masks[i],masks[j]);if(hi<cut){P.push({key:x,lo,hi});if(P.length>100)return{status:'P_CAP_EXCEEDED',Pmin:P.length,countsPartial:counts,scoreExposed:false,seconds:(Date.now()-st)/1000}}else if(minQ===null||lo<minQ)minQ=lo}}
if(counts.reduce((a,b)=>a+b,0)!==1002001||minQ<=E)throw Error('census');
const pi=new Map(P.map((p,i)=>[p.key,i]));
function masksOf(N){let a=[];for(let m=0;m<1<<14;m++)if(bitcount(m)===N){let k=0,lo=0n,hi=0n;for(let j=0;j<14;j++)if(m>>j&1){k+=j;lo+=el[j];hi+=eu[j]}a.push({m,k:k%14,lo,hi})}return a}
let up5=masksOf(5),dn3=masksOf(3),P1=[],counts1=Array(14).fill(0);if(up5.length*dn3.length!==728728)throw Error('M1 census');
for(let a of up5)for(let b of dn3){let k=(a.k+b.k)%14;counts1[k]++;if(k!==0)continue;let lo=a.lo+b.lo,hi=a.hi+b.hi;if(lo<cut&&hi>=cut)throw Error('M1 cutoff ambiguity');if(hi<cut)P1.push({key:key(a.m,b.m),lo,hi})}
const pi1=new Map(P1.map((p,i)=>[p.key,i]));let raise=Array.from({length:P1.length},()=>Array(P.length).fill(0n)),raiseLinks=0;
for(let j=0;j<P.length;j++){let p=P[j],[a,b]=decode(p.key);for(let k=0;k<14;k++)if((b>>k&1)&&!(a>>k&1)){let aa=a^(1<<k),bb=b^(1<<k),i=pi1.get(key(aa,bb));if(i===undefined||P1[i].lo!==p.lo||P1[i].hi!==p.hi)throw Error('S+ closure');let sign=(4+bitcount(b&((1<<k)-1))+bitcount(a&((1<<k)-1)))%2?-1n:1n;raise[i][j]+=sign;raiseLinks++}}
const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a},F=(n,d=1n)=>{if(!d)throw Error('rational');if(d<0n){n=-n;d=-d}let g=gcd(n,d);return[n/g,d/g]},sub=(a,b)=>F(a[0]*b[1]-b[0]*a[1],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),mulF=(a,b)=>F(a[0]*b[0],a[1]*b[1]);
let rr=raise.map(r=>r.map(v=>F(v))),pivcols=[],rank=0;
for(let j=0;j<P.length&&rank<P1.length;j++){let i=rank;while(i<P1.length&&!rr[i][j][0])i++;if(i===P1.length)continue;[rr[rank],rr[i]]=[rr[i],rr[rank]];let v=rr[rank][j];for(let k=j;k<P.length;k++)rr[rank][k]=div(rr[rank][k],v);for(let i=0;i<P1.length;i++)if(i!==rank&&rr[i][j][0]){let x=rr[i][j];for(let k=j;k<P.length;k++)rr[i][k]=sub(rr[i][k],mulF(x,rr[rank][k]))}pivcols.push(j);rank++}
if(rank!==P1.length)throw Error('S+ rank');let free=Array.from({length:P.length},(_,i)=>i).filter(i=>!pivcols.includes(i)),W=Array.from({length:P.length},()=>Array(free.length).fill(0n));
for(let j=0;j<free.length;j++){let c=free[j],d=1n;for(let i=0;i<rank;i++){let b=rr[i][c][1];d=d/gcd(d,b)*b}W[c][j]=d;for(let i=0;i<rank;i++)W[pivcols[i]][j]=-rr[i][c][0]*(d/rr[i][c][1])}
for(let i=0;i<raise.length;i++)for(let j=0;j<free.length;j++)if(raise[i].reduce((s,v,k)=>s+v*W[k][j],0n)!==0n)throw Error('kernel');
for(let a=0;a<free.length;a++)for(let b=0;b<free.length;b++)if(a===b?W[free[a]][b]<=0n:W[free[a]][b]!==0n)throw Error('independent');
notify({P:P.length,P1:P1.length,singlets:free.length,raiseLinks,K0count:counts[0],M1K0count:counts1[0],minQ:String(minQ),seconds:(Date.now()-st)/1000});
const opsCache=new Map();function ops(m){let o=opsCache.get(m);if(o)return o;o=Array.from({length:14},()=>[]);for(let i=0;i<14;i++)if(m>>i&1)for(let j=0;j<14;j++)if(i===j||!(m>>j&1)){let sign=1;if(i!==j){let lo=Math.min(i,j),hi=Math.max(i,j),between=m&((1<<hi)-(1<<(lo+1)));if(bitcount(between)%2)sign=-1}let target=i===j?m:m^(1<<i)^(1<<j);o[(j-i+14)%14].push([target,sign])}opsCache.set(m,o);return o}
let vis=0,links=0,internal=0;function act(x,count=true){let[a,b]=decode(x),A=ops(a),B=ops(b),out=new Map();for(let k=0;k<14;k++)for(let [i,sa] of A[k])for(let [j,sb] of B[(14-k)%14]){if(count&&++vis>16000)throw Error('CAR cap');let z=key(i,j);out.set(z,(out.get(z)??0)+sa*sb)}for(let [k,v] of out)if(v===0)out.delete(k);return out}
const n=P.length,Z=()=>Array.from({length:n},()=>Array(n).fill(0n));let Di=Z(),children=new Map(),qmin=null;
for(let j=0;j<n;j++){let p=P[j],action=act(p.key); for(let [x,v] of action){let i=pi.get(x);if(i!==undefined){Di[i][j]=BigInt(v);internal++}else{let[a,b]=decode(x),ia=ix.get(a),ib=ix.get(b);if(ia===undefined||ib===undefined||(mom[ia]+mom[ib])%14!==0)throw Error('Q physical');let lo=tl[ia]+tl[ib];if(lo<cut||lo<=E)throw Error('Q denominator');if(qmin===null||lo<qmin)qmin=lo;let z=children.get(x);if(z===undefined){z={lo,vec:new Map()};children.set(x,z)}z.vec.set(j,BigInt(v));links++}}
}
for(let i=0;i<n;i++){if(Di[i][i]!==16n)throw Error('diag');for(let j=0;j<n;j++)if(Di[i][j]!==Di[j][i])throw Error('Hermitian')}
const grid=10n**24n,S=Z();let ceil=(a,b)=>{if(a<0n||b<=0n)throw Error('ceil');return(a+b-1n)/b};let maxWeight=0n;
for(let {lo,vec} of children.values()){let wt=ceil(grid*den,196n*(lo-E));if(wt>maxWeight)maxWeight=wt;for(let [i,a]of vec)for(let [j,b]of vec)S[i][j]+=wt*a*b}
const M=Di.map((r,i)=>r.map((v,j)=>(v+(i===j?1n:0n))*grid)),A=M.map((r,i)=>r.map((v,j)=>v+14n*S[i][j])),as=14n*grid,Q=2n**30n;
let X;if(frozenX!==null){if(frozenX.length!==n||frozenX.some(r=>r.length!==n))throw Error('frozen X shape');X=frozenX.map(r=>r.map(BigInt));}else{let Af=A.map(r=>r.map(v=>Number(v)/Number(as))),Mf=M.map(r=>r.map(v=>Number(v)/Number(as))),L=Array.from({length:n},()=>new Float64Array(n));
for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let v=Af[i][j];for(let k=0;k<j;k++)v-=L[i][k]*L[j][k];if(i===j){if(!(v>0))throw Error('proposal Cholesky');L[i][j]=Math.sqrt(v)}else L[i][j]=v/L[j][j]}
X=Z();for(let j=0;j<n;j++){let y=new Float64Array(n),x=new Float64Array(n);for(let i=0;i<n;i++){let s=Mf[i][j];for(let k=0;k<i;k++)s-=L[i][k]*y[k];y[i]=s/L[i][i]}for(let i=n-1;i>=0;i--){let s=y[i];for(let k=i+1;k<n;k++)s-=L[k][i]*x[k];x[i]=s/L[i][i]}for(let i=0;i<n;i++){let z=Math.round(x[i]*Number(Q));if(!Number.isSafeInteger(z))throw Error('dyadic guard');X[i][j]=BigInt(z)}}}
const mul=(a,b)=>{let c=Z();for(let i=0;i<n;i++)for(let k=0;k<n;k++)if(a[i][k])for(let j=0;j<n;j++)c[i][j]+=a[i][k]*b[k][j];return c},trans=a=>a.map((r,i)=>r.map((v,j)=>a[j][i])),MX=mul(M,X),XA=mul(trans(X),mul(A,X)),factor=den/grid;
let newC=Z(),oldC=Z();for(let i=0;i<n;i++)for(let j=0;j<n;j++){newC[i][j]=factor*(Q*(MX[i][j]+MX[j][i])-XA[i][j]);oldC[i][j]=factor*(grid*Di[i][j]-14n*S[i][j]);if(i===j){newC[i][j]+=(14n*(P[i].lo-E)-den)*Q*Q;oldC[i][j]+=14n*(P[i].lo-E)}}
function bareiss(A){let n=A.length,a=A.map(r=>r.slice()),prev=1n,piv=[];for(let k=0;k<n;k++){let p=a[k][k];piv.push(String(p));if(p<=0n)return{pass:false,negative:p<0n,failed:k+1,piv};for(let i=k+1;i<n;i++)for(let j=i;j<n;j++){let v=a[i][j]*p-a[i][k]*a[k][j];if(v%prev)throw Error('Bareiss division');a[i][j]=a[j][i]=v/prev}prev=p;if(Date.now()-st>650000)throw Error('time')}return{pass:true,negative:false,failed:null,piv}}
for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(newC[i][j]!==newC[j][i]||oldC[i][j]!==oldC[j][i])throw Error('sym');
function restrict(C){let d=free.length,A=Array.from({length:n},()=>Array(d).fill(0n)),R=Array.from({length:d},()=>Array(d).fill(0n));for(let i=0;i<n;i++)for(let k=0;k<n;k++)if(C[i][k])for(let j=0;j<d;j++)A[i][j]+=C[i][k]*W[k][j];for(let i=0;i<d;i++)for(let k=0;k<n;k++)if(W[k][i])for(let j=0;j<d;j++)R[i][j]+=W[k][i]*A[k][j];return R}
let oldS0=restrict(oldC),newS0=restrict(newC);for(let i=0;i<free.length;i++)for(let j=0;j<free.length;j++)if(oldS0[i][j]!==oldS0[j][i]||newS0[i][j]!==newS0[j][i])throw Error('projected sym');
let oldPSD=bareiss(oldS0),newPSD=bareiss(newS0);
const ser=a=>a.map(r=>r.map(String));return{root:[String(rootLo),String(rootHi)],den:String(den),E:String(E),cut:String(cut),counts,P:P.map(p=>({key:p.key,lo:String(p.lo),hi:String(p.hi)})),P1:P1.map(p=>({key:p.key,lo:String(p.lo),hi:String(p.hi)})),counts1,raise:ser(raise),rank,raiseLinks,pivcols,free,W:ser(W),minQ:String(minQ),qmin:String(qmin),vis,links,internal,children:children.size,grid:String(grid),maxWeight:String(maxWeight),Di:ser(Di),S_u:ser(S),M:ser(M),A:ser(A),Q:String(Q),X:ser(X),oldScale:String(14n*den),newScale:String(14n*den*Q*Q),oldC:ser(oldC),newC:ser(newC),oldS0:ser(oldS0),newS0:ser(newS0),oldPSD,newPSD,seconds:(Date.now()-st)/1000}
}
console.log(JSON.stringify(run(process.argv[2]?JSON.parse(fs.readFileSync(process.argv[2],'utf8')):null)));
