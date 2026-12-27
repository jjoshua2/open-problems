function shellCross(){const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t}return a<0n?-a:a};function q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]}const A=(x,y)=>q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),S=(x,y)=>A(x,[-y[0],y[1]]),M=(x,y)=>q(x[0]*y[0],x[1]*y[1]),D=(x,y)=>q(x[0]*y[1],x[1]*y[0]),C=(x,y)=>x[0]*y[1]-y[0]*x[1],pow=(x,n)=>q(x[0]**BigInt(n),x[1]**BigInt(n)),sum=v=>v.reduce(A,q(0)),fact=n=>{let r=1n;for(let i=2n;i<=BigInt(n);i++)r*=i;return r},choose=(n,k)=>fact(n)/(fact(k)*fact(n-k)),I=(n,a)=>D(q(fact(n)),pow(a,n+1));
function pmul(x,y){let z=Array(x.length+y.length-1).fill(q(0));for(let i=0;i<x.length;i++)for(let j=0;j<y.length;j++)z[i+j]=A(z[i+j],M(x[i],y[j]));return z}
function der(a){return {p:a.p.map((v,i)=>S(i+1<a.p.length?M(q(i+1),a.p[i+1]):q(0),M(a.b,v))),b:a.b}}
function product(a,b){return {p:pmul(a.p,b.p),b:A(a.b,b.b)}}
function int(a,n){return sum(a.p.map((v,i)=>M(v,I(i+n,a.b))))}
function ordered(a,b,l){let out=[];for(let i=0;i<a.p.length;i++)for(let j=0;j<b.p.length;j++){let m=j+1-l;if(m<0){if(b.p[j][0]!==0n)throw Error("negative");continue}for(let k=0;k<=m;k++)out.push(M(M(a.p[i],b.p[j]),M(q(choose(m,k)),M(I(i+2+l+k,A(a.b,b.b)),I(m-k,b.b)))))}return sum(out)}
function coul(a,b,l=0){return A(ordered(a,b,l),ordered(b,a,l))}

let radials=[{p:[q(1)],b:q(1)},{p:[q(2),q(-1)],b:q(1,2)},{p:[q(0),q(1)],b:q(1,2)},{p:[q(27),q(-18),q(2)],b:q(1,3)},{p:[q(0),q(6),q(-1)],b:q(1,3)},{p:[q(0),q(0),q(1)],b:q(1,3)},{p:[q(192),q(-144),q(24),q(-1)],b:q(1,4)},{p:[q(0),q(80),q(-20),q(1)],b:q(1,4)},{p:[q(0),q(0),q(12),q(-1)],b:q(1,4)},{p:[q(0),q(0),q(0),q(1)],b:q(1,4)}],ex=i=>Array.from({length:3},(_,j)=>i===j?1:0),add=(a,b)=>a.map((x,i)=>x+b[i]),mono=(k,c=1)=>[{k,c:q(c)}],mul=(a,b)=>a.flatMap(x=>b.map(y=>({k:add(x.k,y.k),c:M(x.c,y.c)}))),df=n=>{let a=1n;for(let j=n;j>=1;j-=2)a*=BigInt(j);return a},sphere=k=>k.some(v=>v%2)?q(0):q(k.reduce((a,b)=>a*df(b-1),1n),df(k.reduce((a,b)=>a+b,0)+1)),mom=(P,k)=>sum(P.map(x=>M(x.c,sphere(add(x.k,k))))),shift=(a,n)=>({b:a.b,p:Array(n).fill(q(0)).concat(a.p)}),rad=(a,b,l)=>{let one=(x,y)=>A(M(q(-1,2*l-1),ordered(x,shift(y,2),l)),M(q(1,2*l+3),ordered(shift(x,2),y,l)));return A(one(a,b),one(b,a))};
let P0=mono([0,0,0]),P1=[0,1,2].map(i=>mono(ex(i))),P2=[mono([1,1,0]),mono([1,0,1]),mono([0,1,1]),[...mono([2,0,0]),...mono([0,2,0],-1)],[...mono([0,0,2],2),...mono([2,0,0],-1),...mono([0,2,0],-1)]],P3=[mono([1,1,1]),...Array.from({length:3},(_,i)=>{let j=(i+1)%3,k=(i+2)%3;return [...mono(add(ex(i),add(ex(j),ex(j)))),...mono(add(ex(i),add(ex(k),ex(k))),-1)];}),...Array.from({length:3},(_,i)=>{let j=(i+1)%3,k=(i+2)%3;return [...mono(add(ex(i),add(ex(i),ex(i))),2),...mono(add(ex(i),add(ex(j),ex(j))),-3),...mono(add(ex(i),add(ex(k),ex(k))),-3)]})],orb=[[0,P0],[1,P0],...P1.map(p=>[2,p]),[3,P0],...P1.map(p=>[4,p]),...P2.map(p=>[5,p]),[6,P0],...P1.map(p=>[7,p]),...P2.map(p=>[8,p]),...P3.map(p=>[9,p])],n=orb.length;

for(let l=0;l<3;l++){let p=Array(l).fill(q(0));for(let k=0;k<5-l;k++){p.push(M(q((k%2?-1n:1n)*choose(5+l,4-l-k),fact(k)),pow(q(2,5),k)))}for(let k=0;k<=p.length;k++){let fk=k<p.length?p[k]:q(0),fm=k>0?p[k-1]:q(0);if(C(A(M(q(5*(k*(k+1)-l*(l+1))),fk),M(q(10-2*k),fm)),q(0)))throw Error('n5 radial equation');}radials.push({p,b:q(1,5)});let idx=radials.length-1;for(let P of [[P0],P1,P2][l])orb.push([idx,P])}
n=orb.length;
let leg=[[[0,q(1)]],[[1,q(1)]],[[2,q(3,2)],[0,q(-1,2)]],[[3,q(5,2)],[1,q(-3,2)]],[[4,q(35,8)],[2,q(-30,8)],[0,q(3,8)]]],powers=Array.from({length:5},(_,l)=>{let r=[];for(let i=0;i<=l;i++)for(let j=0;j<=l-i;j++){let k=l-i-j;r.push({k:[i,j,k],c:q(fact(l)/(fact(i)*fact(j)*fact(k)))})}return r}),norm=orb.map(([i,a])=>M(int(product(radials[i],radials[i]),2),mom(mul(a,a),[0,0,0])));
let prod=orb.map(([i,a])=>orb.map(([j,b])=>({key:[i,j].sort().join(','),r:product(radials[i],radials[j]),feat:powers.map(p=>p.map(v=>mom(mul(a,b),v.k)))})));
for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(C(M(int(prod[i][j].r,2),prod[i][j].feat[0][0]),q(0)))throw Error('orthogonal '+i+','+j);
function ang(a,b,l){return sum(leg[l].map(([m,w])=>M(w,sum(powers[m].map((v,k)=>M(v.c,M(a.feat[m][k],b.feat[m][k])))))))}


function orientMonomial(a,b,R,S){let z=q(0);for(let j=0;j<=R;j++)z=A(z,M(q(choose(R,j)),M(I(j+S,A(a,b)),I(R-j,a))));return z}
function orientKernel(a,b,l,p){let z=q(0);for(let [m,coef] of leg[l])for(let i=0;i<=m;i++)for(let j=0;j<=m-i;j++){let k=m-i-j, h=p+2+2*k; // r^(2i) s^(2j) u^(2k)
let multin=fact(m)/(fact(i)*fact(j)*fact(k)), factor=M(M(q(2*l+1,2n**BigInt(m+1)),coef),q((k%2?-1n:1n)*multin,h));for(let v=1;v<=h;v+=2){let fac=M(factor,q(2n*choose(h,v)));for(let ai=0;ai<a.p.length;ai++)for(let bi=0;bi<b.p.length;bi++){if(!a.p[ai][0]||!b.p[bi][0])continue;let R=ai+1-m+2*i+h-v,S=bi+1-m+2*j+v;if(R<0||S<0)throw Error('negative exponent');z=A(z,M(M(fac,M(a.p[ai],b.p[bi])),orientMonomial(a.b,b.b,R,S)))}}}
return z}
function kernel(a,b,l,p){return A(orientKernel(a,b,l,p),orientKernel(b,a,l,p))}

let Pairs=[];for(let k=0;k<14;k++)for(let l=14;l<39;l++)Pairs.push([k,l]);
let res={};for(let p of [-1,1,2,3]){res[p]=Pairs.map(([i,j])=>{let a=prod[i][0],b=prod[j][0],v=q(0);for(let l=0;l<=4;l++){let w=ang(a,b,l);if(w[0])v=A(v,M(w,p===-1?coul(a.r,b.r,l):kernel(a.r,b.r,l,p)))}return v.join('/')})}
return {norm:norm.map(x=>x.join('/')),pairs:Pairs,overlaps:res}
}
function shellDiagnostic(pair,sol,chi,newRows){
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a},f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error('zero');let d=gcd(a,b);return[a/d,b/d]},P=s=>f(...s.split('/')),A=(a,b)=>f(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),S=(a,b)=>A(a,[-b[0],b[1]]),M=(a,b)=>f(a[0]*b[0],a[1]*b[1]),D=(a,b)=>f(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],sum=v=>v.reduce(A,f(0)),str=x=>x.join('/'),tick=x=>{let t=x[0]*10n**12n,n=t/x[1];return[String(n-(t<0n&&t%x[1]!==0n?1n:0n)),String(n+(t>0n&&t%x[1]!==0n?1n:0n))]};
function assert(v,m){if(!v)throw Error(m)}
assert(newRows.norm.length===39&&newRows.pairs.length===350,'shell count');assert(newRows.norm.slice(0,30).every((v,i)=>v===pair.norm[i]),'prior orbital norms');
let x=sol[1],w=Array(228).fill(f(0));for(let j=0;j<x.idx.length;j++)w[x.idx[j]]=P(x.q[j]);
let r=S(f(5,8),P(x.diagonal)),schur=M(r,f(1,16)),G=pair.G.map(P),c=chi.chi.map(P);
let Q=S(f(1,24),sum(G.slice(0,196).map((v,j)=>D(M(c[j],c[j]),v))));Q=A(Q,sum(G.slice(196).map((v,j)=>S(M(M(w[j+196],w[j+196]),v),M(f(2),M(w[j+196],c[j+196]))))));
let norm=newRows.norm.map(P),map=new Map(pair.pairs.map((x,i)=>[x.join(),i])),seen=new Set();
let n4=f(0),n5=f(0);
for(let j=0;j<newRows.pairs.length;j++){let [a,b]=newRows.pairs[j];assert(a>=0&&a<14&&b>=14&&b<39&&!seen.has(a+','+b),'one-ext coverage');seen.add(a+','+b);let idx=map.get(a+','+b),g=M(norm[a],norm[b]),v=P(newRows.overlaps[-1][j]);if(idx!==undefined){assert(cmp(g,G[idx])===0n&&cmp(v,c[idx])===0n,'old B overlap');v=S(v,M(w[idx],g))}let z=M(f(2),D(M(v,v),g));if(b<30)n4=A(n4,z);else n5=A(n5,z)}
let other=S(S(Q,n4),n5);assert(other[0]>0n,'tail');
let ratios=[n4,n5,other,Q].map(v=>D(v,schur)),alpha=f(1,2),beta=f(5,2),betaTail=f(5);assert(cmp(A(D(f(2),beta),D(f(1),betaTail)),D(S(f(1),alpha),alpha))===0n,'Cauchy allocation');
const improvement=M(f(3),S(M(alpha,r),M(f(2),M(beta,ratios[1])))),n5old=A(f(-459,50),M(f(3),P(x.diagonal))),n5new=A(n5old,improvement);
const n6old=A(f(-73,8),M(f(3),P(x.diagonal))),n6new=A(n6old,M(f(3),S(M(alpha,r),M(f(2),M(betaTail,ratios[2])))));
assert(improvement[0]>0n,'gain on witness');assert(cmp(n5new,f(-7492682587325n,1000000000000n))<0n,'binding still short');assert(cmp(n6new,n6old)<0n,'uniform higher-shell remainder failure');
return{r:str(r),schur:str(schur),normQ:str(Q),norm4:str(n4),norm5:str(n5),normR:str(other),ratios:ratios.map(str),ratioTicks:ratios.map(tick),allocation:{alpha:str(alpha),beta4:str(beta),beta5:str(beta),betaR:str(betaTail)},n5WitnessImprovementTick:tick(improvement),n5NewWitnessTick:tick(n5new),n6OldWitnessTick:tick(n6old),n6NewWitnessTick:tick(n6new)}
}
function spatialGate(){
let gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a},q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let d=gcd(a,b);return[a/d,b/d]},A=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),S=(a,b)=>A(a,[-b[0],b[1]]),C=(a,b)=>a[0]*b[1]-a[1]*b[0],str=x=>x.join('/'),tick=x=>{let t=x[0]*10n**12n,n=t/x[1];return[String(n-(t<0n&&t%x[1]!==0n?1n:0n)),String(n+(t>0n&&t%x[1]!==0n?1n:0n))]};
const L=q(-7292776419183n,1000000000000n),goal=q(-7492682587325n,1000000000000n);
return [[16,32],[17,24],[20,20],[20,40],[18,30],[15,15]].map(([R,w])=>{let d=q(15,4*w*w),ext=S(S(L,q(3,R)),d),inside=A(goal,d),margin=S(ext,goal);return{R,w,ball:R+w,imsLoss:str(d),exteriorFloor:str(ext),exteriorTick:tick(ext),interiorPrerequisite:str(inside),interiorTick:tick(inside),marginTick:tick(margin),passExterior:C(ext,goal)>0n}})
}
const fs=require('fs'),pair=JSON.parse(fs.readFileSync(process.argv[2],'utf8')),old=JSON.parse(fs.readFileSync(process.argv[3],'utf8')),corr=JSON.parse(fs.readFileSync(process.argv[4],'utf8'));
const cross=shellCross(),results=shellDiagnostic(pair,old,corr.inverseCross,cross),gates=spatialGate();
console.log(JSON.stringify({cross,results,gates},null,2));
