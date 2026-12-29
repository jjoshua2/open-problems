// Node stdlib. Usage node verify.js [X.json]; default reruns fixed proposal; optional X checks frozen exact dyadic tangent.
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
let P=[],P10=[],counts=Array(14).fill(0),minQ=null,minQ10=null;
for(let i=0;i<masks.length;i++){if(Date.now()-st>650000)throw Error('time');for(let j=0;j<masks.length;j++){let k=(mom[i]+mom[j])%14;counts[k]++;if(k!==4&&k!==10)continue;let lo=tl[i]+tl[j],hi=tu[i]+tu[j];if(lo<cut&&hi>=cut)throw Error('ambiguous cutoff');let x=key(masks[i],masks[j]);if(hi<cut){(k===4?P:P10).push({key:x,lo,hi});if(P.length>100||P10.length>100)throw Error('P cap')}else{if(k===4&&(minQ===null||lo<minQ))minQ=lo;if(k===10&&(minQ10===null||lo<minQ10))minQ10=lo}}}
if(counts.reduce((a,b)=>a+b,0)!==1002001||counts[4]!==counts[10]||minQ!==minQ10||minQ<=E||P.length!==P10.length)throw Error('census');
const refl=m=>{let n=0,occ=[];for(let k=0;k<14;k++)if(m>>k&1){let j=(14-k)%14;n|=1<<j;occ.push(j)}let s=0;for(let i=0;i<occ.length;i++)for(let j=i+1;j<occ.length;j++)if(occ[i]>occ[j])s^=1;return[n,s?-1:1]};
function reflKey(x){let[a,b]=decode(x),[aa,sa]=refl(a),[bb,sb]=refl(b);return[key(aa,bb),sa*sb]}
let pi=new Map(P.map((p,i)=>[p.key,i])),p10=new Map(P10.map((p,i)=>[p.key,i]));
for(let p of P){let [k,s]=reflKey(p.key),j=p10.get(k);if(j===undefined||P10[j].lo!==p.lo||P10[j].hi!==p.hi||reflKey(k)[0]!==p.key||reflKey(k)[1]!==s)throw Error('reflection')}
notify({P:P.length,K4count:counts[4],minQ:String(minQ),seconds:(Date.now()-st)/1000});
const opsCache=new Map();function ops(m){let o=opsCache.get(m);if(o)return o;o=Array.from({length:14},()=>[]);for(let i=0;i<14;i++)if(m>>i&1)for(let j=0;j<14;j++)if(i===j||!(m>>j&1)){let sign=1;if(i!==j){let lo=Math.min(i,j),hi=Math.max(i,j),between=m&((1<<hi)-(1<<(lo+1)));if(bitcount(between)%2)sign=-1}let target=i===j?m:m^(1<<i)^(1<<j);o[(j-i+14)%14].push([target,sign])}opsCache.set(m,o);return o}
let vis=0,links=0,internal=0;function act(x,count=true){let[a,b]=decode(x),A=ops(a),B=ops(b),out=new Map();for(let k=0;k<14;k++)for(let [i,sa] of A[k])for(let [j,sb] of B[(14-k)%14]){if(count&&++vis>16000)throw Error('CAR cap');let z=key(i,j);out.set(z,(out.get(z)??0)+sa*sb)}for(let [k,v] of out)if(v===0)out.delete(k);return out}
const n=P.length,Z=()=>Array.from({length:n},()=>Array(n).fill(0n));let Di=Z(),children=new Map(),qmin=null,reflectionChecks=0;
for(let j=0;j<n;j++){let p=P[j],action=act(p.key);let [rk,rs]=reflKey(p.key);
 // Exact K10 reflection all retained and exterior links, no second independent energy solve.
 // Check one-species bilinear reflection exactly; products yield all opposite-transfer two-species CAR covariance without a second row action.
 for(let mask of decode(p.key)){let [rm,rmSign]=refl(mask),op=ops(mask),rop=ops(rm);
 for(let d=0;d<14;d++){let mirrorMap=new Map(rop[(14-d)%14].map(([k,v])=>[k,v])); // identical-transfer d=0 may repeat diagonal target: all signs +1
 for(let [k,v] of op[d]){let [kk,ks]=refl(k);if(mirrorMap.get(kk)!==rmSign*ks*v)throw Error('reflection bilinear');reflectionChecks++}}}
 for(let [x,v] of action){let [xx,sx]=reflKey(x),[a,b]=decode(xx),ia=ix.get(a),ib=ix.get(b);if((mom[ia]+mom[ib])%14!==10||p10.has(xx)!==pi.has(x))throw Error('reflection child');reflectionChecks++}
 for(let [x,v] of action){let i=pi.get(x);if(i!==undefined){Di[i][j]=BigInt(v);internal++}else{let[a,b]=decode(x),ia=ix.get(a),ib=ix.get(b);if(ia===undefined||ib===undefined||(mom[ia]+mom[ib])%14!==4)throw Error('Q physical');let lo=tl[ia]+tl[ib];if(lo<cut||lo<=E)throw Error('Q denominator');if(qmin===null||lo<qmin)qmin=lo;let z=children.get(x);if(z===undefined){z={lo,vec:new Map()};children.set(x,z)}z.vec.set(j,BigInt(v));links++}}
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
function bareiss(A){let a=A.map(r=>r.slice()),prev=1n,piv=[];for(let k=0;k<n;k++){let p=a[k][k];piv.push(String(p));if(p<=0n)return{pass:false,negative:p<0n,failed:k+1,piv};for(let i=k+1;i<n;i++)for(let j=i;j<n;j++){let v=a[i][j]*p-a[i][k]*a[k][j];if(v%prev)throw Error('Bareiss division');a[i][j]=a[j][i]=v/prev}prev=p;if(Date.now()-st>650000)throw Error('time')}return{pass:true,negative:false,failed:null,piv}}
for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(newC[i][j]!==newC[j][i]||oldC[i][j]!==oldC[j][i])throw Error('sym');
let oldPSD=bareiss(oldC),newPSD=bareiss(newC);
const ser=a=>a.map(r=>r.map(String));return{root:[String(rootLo),String(rootHi)],den:String(den),E:String(E),cut:String(cut),counts,P:P.map(p=>({key:p.key,lo:String(p.lo),hi:String(p.hi)})),P10:P10.map(p=>({key:p.key,lo:String(p.lo),hi:String(p.hi)})),minQ:String(minQ),qmin:String(qmin),vis,links,internal,children:children.size,reflectionChecks,grid:String(grid),maxWeight:String(maxWeight),Di:ser(Di),S_u:ser(S),M:ser(M),A:ser(A),Q:String(Q),X:ser(X),oldScale:String(14n*den),newScale:String(14n*den*Q*Q),oldC:ser(oldC),newC:ser(newC),oldPSD,newPSD,seconds:(Date.now()-st)/1000}
}
console.log(JSON.stringify(run(process.argv[2]?JSON.parse(fs.readFileSync(process.argv[2],'utf8')):null)));
