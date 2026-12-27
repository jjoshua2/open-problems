function auditHeH(proposal){
const Q=10n**125n, z=[0n,0n], o=[Q,Q], t2=[2n*Q,2n*Q];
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
let ex=sub(plus(P.n,B.n),dot(v,u)),en=ex[0]>=0n?expNeg(ex):ex[1]<=0n?posdiv(o,expNeg(neg(ex))):[expNeg([ex[1],ex[1]])[0],posdiv(o,expNeg([-ex[0],-ex[0]]))[1]];
let ov=posdiv(en,mul(D,sqrt(D)));
// independent gradient overlap: 1/2 \int grad phi_A dot grad phi_B; per-coordinate covariance C/2.
let AB=matmul(P.M,B.M),ABC=matmul(AB,C);
let offA=mv(P.M,u).map((x,i)=>sub(x,P.l[i])),offB=mv(B.M,u).map((x,i)=>sub(x,B.l[i]));
let K=plus(scale(plus(ABC[0][0],ABC[1][1]),3),scale(dot(offA,offB),2));
let V=nuc;for(let i=0;i<2;i++){V=sub(V,scale(coulomb(C[i][i],square(u[i])),2));V=sub(V,coulomb(C[i][i],square(sub(u[i],R))))}
V=plus(V,coulomb(sub(plus(C[0][0],C[1][1]),scale(C[0][1],2)),square(sub(u[0],u[1]))));return[ov,mul(ov,plus(K,V))]}

const swap=p=>[p[2],p[3],p[0],p[1],p[4]],keys=new Set(),n=proposal.basis.length,dim=proposal.vecs.length,parsed=proposal.basis.map(parse),swapped=proposal.basis.map(p=>parse(swap(p)));require(proposal.sgn===1||proposal.sgn===-1,'sign');for(let p of proposal.basis){let a=JSON.stringify(p),b=JSON.stringify(swap(p)),k=a<b?a:b;require(!keys.has(k),'duplicate orbit');keys.add(k);require(proposal.sgn===1||a!==b,'odd fixed point')}
require(proposal.vecs.every(v=>v.q.length===n&&v.q.every(Number.isSafeInteger)),'integer q');let qs=proposal.vecs.map(v=>v.q.map(BigInt)),G=Array.from({length:dim},()=>Array(dim).fill(z)),H=Array.from({length:dim},()=>Array(dim).fill(z));for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let a=elem(parsed[i],parsed[j]),b=elem(parsed[i],swapped[j]),g=plus(a[0],scale(b[0],proposal.sgn)),h=plus(a[1],scale(b[1],proposal.sgn));for(let k=0;k<dim;k++)for(let l=0;l<=k;l++){let w=qs[k][i]*qs[l][j]+(i===j?0n:qs[k][j]*qs[l][i]);if(w){G[k][l]=plus(G[k][l],scale(g,w));H[k][l]=plus(H[k][l],scale(h,w))}}}
for(let i=0;i<dim;i++)for(let j=0;j<i;j++){G[j][i]=G[i][j];H[j][i]=H[i][j]}
function leading(A){let d=[A[0][0]];if(A.length===2)d.push(sub(mul(A[0][0],A[1][1]),square(A[0][1])));require(A.length<=2,'group cap');return{pass:d.every(x=>x[0]>0n),negative:d.some(x=>x[1]<0n),leading:d.map(x=>x.map(String))}}
let T=10n**12n,results=[];for(let group of proposal.groups){let ids=group.ids,gg=ids.map(i=>ids.map(j=>G[i][j])),hh=ids.map(i=>ids.map(j=>H[i][j])),gram=leading(gg);require(gram.pass,'Gram');let E=posdiv(hh[0][0],gg[0][0]),first=[String(fl(E[0]*T,Q)),String(ce(E[1]*T,Q))],exc=first,bounds=null;if(ids.length===2){let gate=e=>leading(gg.map((r,i)=>r.map((v,j)=>sub(scale(v,e,T),hh[i][j])))),l=-4n*T,u=0n;require(gate(l).negative&&gate(u).pass,'initial bounds');while(u-l>1n){let m=fl(l+u,2n),s=gate(m);if(s.pass)u=m;else if(s.negative)l=m;else throw Error('gate ambiguity '+m)}exc=[String(l),String(u)];bounds={lower:gate(l),upper:gate(u)}}results.push({label:group.label,k:group.k,first,exc,gram,bounds,G:gg.map(r=>r.map(v=>v.map(String))),H:hh.map(r=>r.map(v=>v.map(String)))})}
return{sgn:proposal.sgn,mode:proposal.mode,precision:125,results,tally}
}

if(typeof require!=='undefined'){let fs=require('fs'),r=f=>JSON.parse(fs.readFileSync(f,'utf8')),inputs=r(process.argv[2]),author=process.argv.slice(3).map(r),out=inputs.map(auditHeH);let n=0;for(let [i,a]of out.entries()){let b=author[i];for(let [j,x]of a.results.entries()){let y=b.results[j];if(JSON.stringify(x.first)!==JSON.stringify(y.first)||JSON.stringify(x.exc)!==JSON.stringify(y.exc)||!x.gram.pass||x.bounds&&(!x.bounds.upper.pass||!x.bounds.lower.negative))throw Error('gate');for(let k of ['G','H'])for(let l=0;l<x[k].length;l++)for(let m=0;m<x[k][l].length;m++){let a=x[k][l][m].map(BigInt),b=y[k][l][m].map(z=>BigInt(z)*10n**25n);if(a[0]>b[1]||b[0]>a[1])throw Error('matrix intersection');n++}}}console.log(JSON.stringify({results:out,intersections:n},null,2))}
