function independent(ins){
const Q=10n**145n, z=[0n,0n], o=[Q,Q], t2=[2n*Q,2n*Q];
function require(x,m){if(!x)throw Error(m)}
function fl(a,b){require(b>0n,'den');return a/b-(a<0n&&a%b!==0n?1n:0n)}
function ce(a,b){return -fl(-a,b)}
function rational(a,b=1n){a=BigInt(a);b=BigInt(b);return[fl(a*Q,b),ce(a*Q,b)]}
function dec(x){let s=String(x),m=s.includes('.')?s.split('.')[1].length:0;return rational(BigInt(s.replace('.','')),10n**BigInt(m))}
function plus(x,y){return[x[0]+y[0],x[1]+y[1]]}
function neg(x){return[-x[1],-x[0]]}
function sub(x,y){return plus(x,neg(y))}
function mul(x,y){let v=[x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]],lo=v.reduce((a,b)=>a<b?a:b),hi=v.reduce((a,b)=>a>b?a:b);return[fl(lo,Q),ce(hi,Q)]}
function scale(x,n,d=1n){n=BigInt(n);d=BigInt(d);return n>=0n?[fl(x[0]*n,d),ce(x[1]*n,d)]:[fl(x[1]*n,d),ce(x[0]*n,d)]}
function posdiv(x,y){require(y[0]>0n,'positive division');return mul(x,[fl(Q*Q,y[1]),ce(Q*Q,y[0])])}
function square(x){if(x[0]>=0n)return mul(x,x);if(x[1]<=0n)return mul(neg(x),neg(x));return[0n,ce(((-x[0])>x[1]?-x[0]:x[1])**2n,Q)]}
function isqrt(x){require(x>=0n,'sqrt');if(x<2n)return x;let a=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let b=(a+x/a)>>1n;if(b>=a)return a;a=b}}
function sqrt(x){require(x[0]>=0n,'sqrt domain');let a=isqrt(x[0]*Q),b=isqrt(x[1]*Q);return[a,b*b===x[1]*Q?b:b+1n]}
function matmul(X,Y){return X.map((r,i)=>Y[0].map((_,j)=>r.reduce((s,v,k)=>plus(s,mul(v,Y[k][j])),z)))}
function mv(X,v){return X.map(r=>r.reduce((s,a,k)=>plus(s,mul(a,v[k])),z))}
function dot(x,y){return x.reduce((s,v,i)=>plus(s,mul(v,y[i])),z)}
function det(X){return sub(mul(X[0][0],X[1][1]),mul(X[0][1],X[1][0]))}
function inverse(X){let d=det(X);return [[posdiv(X[1][1],d),posdiv(neg(X[0][1]),d)],[posdiv(neg(X[1][0]),d),posdiv(X[0][0],d)]]}
function mplus(A,B){return A.map((r,i)=>r.map((v,j)=>plus(v,B[i][j])))}
function sum(a){return a.reduce(plus,z)}
// independent arctangent fixed interval, alternating tail bound.
function atan(n){let r=z,p=BigInt(n);for(let j=0;j<110;j++){let x=rational(j%2?-1n:1n,BigInt(2*j+1)*p);r=plus(r,x);p*=BigInt(n*n)}let next=rational(1n,221n*p);return[r[0],r[1]+next[1]]}
const pi=sub(scale(atan(5),16),scale(atan(239),4)), R=rational(1829n,1250n), R2=square(R), nuc=posdiv(t2,R);
let tally={pair:0,boysSmall:0,boysLarge:0,exp:0};
const expoCache=new Map, boysCache=new Map;
function expNeg(a){require(a[0]>=0n,'exp nonneg');let key=a.join(',');if(expoCache.has(key))return expoCache.get(key);tally.exp++;
let b=a,k=0;while(b[1]>Q/4n){b=[fl(b[0],2n),ce(b[1],2n)];k++}
let s=o,term=o;for(let j=1;j<=105;j++){term=scale(mul(term,b),1,j);s=plus(s,term)}
let nxt=scale(mul(term,b),1,106),ratio=scale(b,1,107), tail=posdiv(nxt,sub(o,ratio));s=[s[0],s[1]+tail[1]];
let out=posdiv(o,s);for(let j=0;j<k;j++)out=square(out);expoCache.set(key,out);return out}
// direct alternating Taylor integration of exp(-t*u^2) for smaller t.
// For large t use integral of full Gaussian and rigorous omitted tail.
function boys(t){t=[t[0]<0n?0n:t[0],t[1]];require(t[1]>=0n,'t');let key=t.join(',');if(boysCache.has(key))return boysCache.get(key);let res;
if(t[0]>=64n*Q){tally.boysLarge++;let bulk=scale(sqrt(posdiv(pi,t)),1,2);let tail=posdiv(expNeg(t),scale(t,2));res=[bulk[0]-tail[1],bulk[1]]}
else {tally.boysSmall++;let term=o,s=o;let done=false;for(let j=1;j<1000;j++){term=scale(mul(term,t),2*j-1,j*(2*j+1));s=j%2?sub(s,term):plus(s,term);let next=scale(mul(term,t),2*j+1,(j+1)*(2*j+3));if(BigInt(j+1)*Q>t[1]&&next[1]<10n**18n){res=j%2?[s[0],s[1]+next[1]]:[s[0]-next[1],s[1]];done=true;break}}require(done,'boys remainder')}
boysCache.set(key,res);return res}
function coulomb(cov,d2){let a=posdiv(o,cov);return scale(mul(sqrt(posdiv(a,pi)),boys(mul(a,d2))),2)}
function parse(p){let [a,b,c,d,e]=p.map(dec);let M=[[plus(plus(a,b),e),neg(e)],[neg(e),plus(plus(c,d),e)]];require(M[0][0][0]>0n&&det(M)[0]>0n,'PD primitive');return {M,l:[mul(b,R),mul(d,R)],n:mul(plus(b,d),R2)}}
function elem(P,B){tally.pair++;let M=mplus(P.M,B.M), D=det(M),C=inverse(M),v=P.l.map((x,i)=>plus(x,B.l[i])),u=mv(C,v);
let ex=sub(plus(P.n,B.n),dot(v,u));ex=[ex[0]<0n?0n:ex[0],ex[1]];require(ex[1]>=0n,'negative exponent');
let ov=posdiv(expNeg(ex),mul(D,sqrt(D)));
// independent gradient overlap: 1/2 \int grad phi_A dot grad phi_B; per-coordinate covariance C/2.
let AB=matmul(P.M,B.M),ABC=matmul(AB,C);
let offA=mv(P.M,u).map((x,i)=>sub(x,P.l[i])),offB=mv(B.M,u).map((x,i)=>sub(x,B.l[i]));
let K=plus(scale(plus(ABC[0][0],ABC[1][1]),3),scale(dot(offA,offB),2));
let V=nuc;for(let i=0;i<2;i++){V=sub(V,scale(coulomb(C[i][i],square(u[i])),2));V=sub(V,coulomb(C[i][i],square(sub(u[i],R))))}
V=plus(V,coulomb(sub(plus(C[0][0],C[1][1]),scale(C[0][1],2)),square(sub(u[0],u[1]))));return[ov,mul(ov,plus(K,V))]}
let cache=new Map;
const swap=p=>[p[2],p[3],p[0],p[1],p[4]];
function projected(x){let raw=new Map;for(let j=0;j<x.basis.length;j++){let p=x.basis[j],s=swap(p);for(let [v,sg] of [[p,1],[s,x.sgn]]){let k=JSON.stringify(v);if(!raw.has(k))raw.set(k,{p:v,coeff:x.vecs.map(_=>0n)});let r=raw.get(k);r.coeff=r.coeff.map((c,i)=>c+BigInt(x.vecs[i].q[j])*BigInt(sg))}}
let r=[...raw.entries()].filter(([k,e])=>e.coeff.some(v=>v!==0n)).sort(([a],[b])=>a.localeCompare(b)),n=x.vecs.length;
let G=Array.from({length:n},()=>Array.from({length:n},()=>z)),H=Array.from({length:n},()=>Array.from({length:n},()=>z));
for(let i=0;i<r.length;i++)for(let j=0;j<=i;j++){let [a,u]=r[i],[b,v]=r[j],key=a+';'+b;if(!cache.has(key))cache.set(key,elem(parse(u.p),parse(v.p)));let [g,h]=cache.get(key);for(let k=0;k<n;k++)for(let l=0;l<=k;l++){let c=u.coeff[k]*v.coeff[l];if(i!==j)c+=v.coeff[k]*u.coeff[l];if(c){G[k][l]=plus(G[k][l],scale(g,c,2));H[k][l]=plus(H[k][l],scale(h,c,2))}}}
for(let k=0;k<n;k++)for(let l=0;l<k;l++){G[l][k]=G[k][l];H[l][k]=H[k][l]}
function checkSPD(A){let leading=[];for(let n=1;n<=A.length;n++){let d;if(n===1)d=A[0][0];else if(n===2)d=sub(mul(A[0][0],A[1][1]),square(A[0][1]));else {require(n===3,'dimension');let[a,b,c]=A[0],[_,d0,e]=A[1],[__,___,f]=A[2];d=sum([mul(mul(a,d0),f),scale(mul(mul(b,c),e),2),neg(mul(a,square(e))),neg(mul(d0,square(c))),neg(mul(f,square(b)))])}leading.push(d)}
return{pass:leading.every(d=>d[0]>0n),negative:leading.some(d=>d[1]<0n),leading:leading.map(d=>d.map(String))}}
let gates=x.gates.map(({k,energy})=>({k,energy,...checkSPD(G.slice(0,k).map((r,i)=>r.slice(0,k).map((v,j)=>sub(mul(dec(energy),v),H[i][j]))))}));
let e=posdiv(H[0][0],G[0][0]),q12=10n**12n;
return {sgn:x.sgn,raw:r.length,E:[String(fl(e[0]*q12,Q)),String(ce(e[1]*q12,Q))],gram:checkSPD(G),gates,G:G.map(r=>r.map(v=>v.map(String))),H:H.map(r=>r.map(v=>v.map(String)))}
}
return {scale:145,results:ins.map(projected),tally};
}

const fs=require('fs');
const [input,prior,source,author]=process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')));
const assert=(x,m)=>{if(!x)throw Error(m)};
assert(source.instance_id==="Molecule/HHe-R1.4632_q1_s0_none"&&source.params.N_up===1&&source.params.N_dn===1&&source.params.basis==="none"&&source.params.charge===1&&source.params.geometry[0].el==="He"&&source.params.geometry[1].el==="H"&&JSON.stringify(source.params.geometry.map(x=>x.r))==="[[0,0,0],[0,0,1.4632]]",'official geometry/sector');
const key=p=>JSON.stringify(p),swap=p=>[p[2],p[3],p[0],p[1],p[4]],canon=p=>[key(p),key(swap(p))].sort()[0];
for(const x of input){const origSet=new Set(prior.selected.basis.filter(p=>x.sgn===1||key(p)!==key(swap(p))).map(canon)), reps=new Set(x.basis.map(canon));
assert(x.sgn===1||x.sgn===-1,'spin sign');
assert(origSet.size===reps.size&&reps.size===x.basis.length&&[...origSet].every(k=>reps.has(k)),'orbit set');
assert(x.basis.every(p=>x.sgn===1||key(p)!==key(swap(p))),'no zero projection');
assert(x.vecs.every(v=>v.q.length===x.basis.length&&v.q.every(Number.isSafeInteger)),'integer expansions');}
const result=independent(input);
let comparisons=0;
for(let i=0;i<result.results.length;i++)for(let m of ['G','H'])for(let j=0;j<result.results[i][m].length;j++)for(let k=0;k<result.results[i][m][j].length;k++){let [lo,hi]=result.results[i][m][j][k].map(BigInt),[alo,ahi]=author[i][m][j][k].map(BigInt);let factor=10n**BigInt(180-result.scale);assert(lo*factor<=ahi&&hi*factor>=alo,'author enclosure disjoint');comparisons++}
assert(comparisons===26,'matrix cells');
assert(result.results.every((r,i)=>r.gram.pass&&r.E[0]===author[i].lower&&r.E[1]===author[i].upper&&r.gates.every((g,j)=>g.pass===author[i].rank[j].pass&&g.negative===!g.pass)),'gate and energy replay');
// exact spectral arithmetic at 1e-12 Ha ticks from independently audited previous one-electron h0, rank threshold h1 and existing L.
const D=1829000000n;
const pole=-5014909237n,ess=-2463454237n;
assert((-2713753n-1395000n)*1829n+2500000000n===pole,'pole');
assert(-2713753n*1829n+2500000000n===ess,'essential floor');
const fl=(a,b)=>a/b-(a<0n&&a%b!==0n?1n:0n);
let f=10n**12n, poleTick=fl(pole*f,D),essTick=fl(ess*f,D),L=-3132145479718n,U=BigInt(result.results[0].E[1]);
assert(poleTick>U&&essTick>U,'isolated unique ground');
let q=[-1944676000000n,-1517499000000n,-1585611000000n];assert(q.every(e=>e<essTick),'all gate levels discrete');
result.spectral={poleTick:String(poleTick),essTick:String(essTick),gapTick:String(poleTick-U),groundImprovementTick:String(-2967931467916n-U),singletSecondGapUpperTick:String(q[0]-L),singletThirdGapUpperTick:String(q[1]-L),tripletSecondGapUpperTick:String(q[2]-L),comparisonCells:comparisons};
console.log(JSON.stringify(result,null,2));
