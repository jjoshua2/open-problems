function inverseCross(){const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t}return a<0n?-a:a};function q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]}const A=(x,y)=>q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),S=(x,y)=>A(x,[-y[0],y[1]]),M=(x,y)=>q(x[0]*y[0],x[1]*y[1]),D=(x,y)=>q(x[0]*y[1],x[1]*y[0]),C=(x,y)=>x[0]*y[1]-y[0]*x[1],pow=(x,n)=>q(x[0]**BigInt(n),x[1]**BigInt(n)),sum=v=>v.reduce(A,q(0)),fact=n=>{let r=1n;for(let i=2n;i<=BigInt(n);i++)r*=i;return r},choose=(n,k)=>fact(n)/(fact(k)*fact(n-k)),I=(n,a)=>D(q(fact(n)),pow(a,n+1));
function pmul(x,y){let z=Array(x.length+y.length-1).fill(q(0));for(let i=0;i<x.length;i++)for(let j=0;j<y.length;j++)z[i+j]=A(z[i+j],M(x[i],y[j]));return z}
function der(a){return {p:a.p.map((v,i)=>S(i+1<a.p.length?M(q(i+1),a.p[i+1]):q(0),M(a.b,v))),b:a.b}}
function product(a,b){return {p:pmul(a.p,b.p),b:A(a.b,b.b)}}
function int(a,n){return sum(a.p.map((v,i)=>M(v,I(i+n,a.b))))}
function ordered(a,b,l){let out=[];for(let i=0;i<a.p.length;i++)for(let j=0;j<b.p.length;j++){let m=j+1-l;if(m<0){if(b.p[j][0]!==0n)throw Error("negative");continue}for(let k=0;k<=m;k++)out.push(M(M(a.p[i],b.p[j]),M(q(choose(m,k)),M(I(i+2+l+k,A(a.b,b.b)),I(m-k,b.b)))))}return sum(out)}
function coul(a,b,l=0){return A(ordered(a,b,l),ordered(b,a,l))}

let radials=[{p:[q(1)],b:q(1)},{p:[q(2),q(-1)],b:q(1,2)},{p:[q(0),q(1)],b:q(1,2)},{p:[q(27),q(-18),q(2)],b:q(1,3)},{p:[q(0),q(6),q(-1)],b:q(1,3)},{p:[q(0),q(0),q(1)],b:q(1,3)},{p:[q(192),q(-144),q(24),q(-1)],b:q(1,4)},{p:[q(0),q(80),q(-20),q(1)],b:q(1,4)},{p:[q(0),q(0),q(12),q(-1)],b:q(1,4)},{p:[q(0),q(0),q(0),q(1)],b:q(1,4)}],ex=i=>Array.from({length:3},(_,j)=>i===j?1:0),add=(a,b)=>a.map((x,i)=>x+b[i]),mono=(k,c=1)=>[{k,c:q(c)}],mul=(a,b)=>a.flatMap(x=>b.map(y=>({k:add(x.k,y.k),c:M(x.c,y.c)}))),df=n=>{let a=1n;for(let j=n;j>=1;j-=2)a*=BigInt(j);return a},sphere=k=>k.some(v=>v%2)?q(0):q(k.reduce((a,b)=>a*df(b-1),1n),df(k.reduce((a,b)=>a+b,0)+1)),mom=(P,k)=>sum(P.map(x=>M(x.c,sphere(add(x.k,k))))),shift=(a,n)=>({b:a.b,p:Array(n).fill(q(0)).concat(a.p)}),rad=(a,b,l)=>{let one=(x,y)=>A(M(q(-1,2*l-1),ordered(x,shift(y,2),l)),M(q(1,2*l+3),ordered(shift(x,2),y,l)));return A(one(a,b),one(b,a))};
let P0=mono([0,0,0]),P1=[0,1,2].map(i=>mono(ex(i))),P2=[mono([1,1,0]),mono([1,0,1]),mono([0,1,1]),[...mono([2,0,0]),...mono([0,2,0],-1)],[...mono([0,0,2],2),...mono([2,0,0],-1),...mono([0,2,0],-1)]],P3=[mono([1,1,1]),...Array.from({length:3},(_,i)=>{let j=(i+1)%3,k=(i+2)%3;return [...mono(add(ex(i),add(ex(j),ex(j)))),...mono(add(ex(i),add(ex(k),ex(k))),-1)];}),...Array.from({length:3},(_,i)=>{let j=(i+1)%3,k=(i+2)%3;return [...mono(add(ex(i),add(ex(i),ex(i))),2),...mono(add(ex(i),add(ex(j),ex(j))),-3),...mono(add(ex(i),add(ex(k),ex(k))),-3)]})],orb=[[0,P0],[1,P0],...P1.map(p=>[2,p]),[3,P0],...P1.map(p=>[4,p]),...P2.map(p=>[5,p]),[6,P0],...P1.map(p=>[7,p]),...P2.map(p=>[8,p]),...P3.map(p=>[9,p])],n=orb.length;
let leg=[[[0,q(1)]],[[1,q(1)]],[[2,q(3,2)],[0,q(-1,2)]],[[3,q(5,2)],[1,q(-3,2)]],[[4,q(35,8)],[2,q(-30,8)],[0,q(3,8)]]],powers=Array.from({length:5},(_,l)=>{let r=[];for(let i=0;i<=l;i++)for(let j=0;j<=l-i;j++){let k=l-i-j;r.push({k:[i,j,k],c:q(fact(l)/(fact(i)*fact(j)*fact(k)))})}return r}),norm=orb.map(([i,a])=>M(int(product(radials[i],radials[i]),2),mom(mul(a,a),[0,0,0])));
let prod=orb.map(([i,a])=>orb.map(([j,b])=>({key:[i,j].sort().join(','),r:product(radials[i],radials[j]),feat:powers.map(p=>p.map(v=>mom(mul(a,b),v.k)))})));
for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(C(M(int(prod[i][j].r,2),prod[i][j].feat[0][0]),q(0)))throw Error('orthogonal '+i+','+j);
function ang(a,b,l){return sum(leg[l].map(([m,w])=>M(w,sum(powers[m].map((v,k)=>M(v.c,M(a.feat[m][k],b.feat[m][k])))))))}

let pairs=Array.from({length:196},(_,i)=>[Math.floor(i/14),i%14]).concat(Array.from({length:16},(_,i)=>[[0,14+i],[14+i,0]]).flat()),G=pairs.map(([i,j])=>M(norm[i],norm[j]));
let chi=pairs.map(([i,j])=>{let a=prod[i][0],b=prod[j][0],v=q(0);for(let l=0;l<=4;l++){let w=ang(a,b,l);if(w[0])v=A(v,M(w,coul(a.r,b.r,l)))}return v});
let fmt=x=>x.join('/');return {norm:norm.map(fmt),G:G.map(fmt),pairs,chi:chi.map(fmt),normChi:"1/24",DChi:"5/128"}
}
function polynomialCross(){const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t}return a<0n?-a:a};function q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]}const A=(x,y)=>q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),S=(x,y)=>A(x,[-y[0],y[1]]),M=(x,y)=>q(x[0]*y[0],x[1]*y[1]),D=(x,y)=>q(x[0]*y[1],x[1]*y[0]),C=(x,y)=>x[0]*y[1]-y[0]*x[1],pow=(x,n)=>q(x[0]**BigInt(n),x[1]**BigInt(n)),sum=v=>v.reduce(A,q(0)),fact=n=>{let r=1n;for(let i=2n;i<=BigInt(n);i++)r*=i;return r},choose=(n,k)=>fact(n)/(fact(k)*fact(n-k)),I=(n,a)=>D(q(fact(n)),pow(a,n+1));
function pmul(x,y){let z=Array(x.length+y.length-1).fill(q(0));for(let i=0;i<x.length;i++)for(let j=0;j<y.length;j++)z[i+j]=A(z[i+j],M(x[i],y[j]));return z}
function der(a){return {p:a.p.map((v,i)=>S(i+1<a.p.length?M(q(i+1),a.p[i+1]):q(0),M(a.b,v))),b:a.b}}
function product(a,b){return {p:pmul(a.p,b.p),b:A(a.b,b.b)}}
function int(a,n){return sum(a.p.map((v,i)=>M(v,I(i+n,a.b))))}
function ordered(a,b,l){let out=[];for(let i=0;i<a.p.length;i++)for(let j=0;j<b.p.length;j++){let m=j+1-l;if(m<0){if(b.p[j][0]!==0n)throw Error("negative");continue}for(let k=0;k<=m;k++)out.push(M(M(a.p[i],b.p[j]),M(q(choose(m,k)),M(I(i+2+l+k,A(a.b,b.b)),I(m-k,b.b)))))}return sum(out)}
function coul(a,b,l=0){return A(ordered(a,b,l),ordered(b,a,l))}

let radials=[{p:[q(1)],b:q(1)},{p:[q(2),q(-1)],b:q(1,2)},{p:[q(0),q(1)],b:q(1,2)},{p:[q(27),q(-18),q(2)],b:q(1,3)},{p:[q(0),q(6),q(-1)],b:q(1,3)},{p:[q(0),q(0),q(1)],b:q(1,3)},{p:[q(192),q(-144),q(24),q(-1)],b:q(1,4)},{p:[q(0),q(80),q(-20),q(1)],b:q(1,4)},{p:[q(0),q(0),q(12),q(-1)],b:q(1,4)},{p:[q(0),q(0),q(0),q(1)],b:q(1,4)}],ex=i=>Array.from({length:3},(_,j)=>i===j?1:0),add=(a,b)=>a.map((x,i)=>x+b[i]),mono=(k,c=1)=>[{k,c:q(c)}],mul=(a,b)=>a.flatMap(x=>b.map(y=>({k:add(x.k,y.k),c:M(x.c,y.c)}))),df=n=>{let a=1n;for(let j=n;j>=1;j-=2)a*=BigInt(j);return a},sphere=k=>k.some(v=>v%2)?q(0):q(k.reduce((a,b)=>a*df(b-1),1n),df(k.reduce((a,b)=>a+b,0)+1)),mom=(P,k)=>sum(P.map(x=>M(x.c,sphere(add(x.k,k))))),shift=(a,n)=>({b:a.b,p:Array(n).fill(q(0)).concat(a.p)}),rad=(a,b,l)=>{let one=(x,y)=>A(M(q(-1,2*l-1),ordered(x,shift(y,2),l)),M(q(1,2*l+3),ordered(shift(x,2),y,l)));return A(one(a,b),one(b,a))};
let P0=mono([0,0,0]),P1=[0,1,2].map(i=>mono(ex(i))),P2=[mono([1,1,0]),mono([1,0,1]),mono([0,1,1]),[...mono([2,0,0]),...mono([0,2,0],-1)],[...mono([0,0,2],2),...mono([2,0,0],-1),...mono([0,2,0],-1)]],P3=[mono([1,1,1]),...Array.from({length:3},(_,i)=>{let j=(i+1)%3,k=(i+2)%3;return [...mono(add(ex(i),add(ex(j),ex(j)))),...mono(add(ex(i),add(ex(k),ex(k))),-1)];}),...Array.from({length:3},(_,i)=>{let j=(i+1)%3,k=(i+2)%3;return [...mono(add(ex(i),add(ex(i),ex(i))),2),...mono(add(ex(i),add(ex(j),ex(j))),-3),...mono(add(ex(i),add(ex(k),ex(k))),-3)]})],orb=[[0,P0],[1,P0],...P1.map(p=>[2,p]),[3,P0],...P1.map(p=>[4,p]),...P2.map(p=>[5,p]),[6,P0],...P1.map(p=>[7,p]),...P2.map(p=>[8,p]),...P3.map(p=>[9,p])],n=orb.length;
let leg=[[[0,q(1)]],[[1,q(1)]],[[2,q(3,2)],[0,q(-1,2)]],[[3,q(5,2)],[1,q(-3,2)]],[[4,q(35,8)],[2,q(-30,8)],[0,q(3,8)]]],powers=Array.from({length:5},(_,l)=>{let r=[];for(let i=0;i<=l;i++)for(let j=0;j<=l-i;j++){let k=l-i-j;r.push({k:[i,j,k],c:q(fact(l)/(fact(i)*fact(j)*fact(k)))})}return r}),norm=orb.map(([i,a])=>M(int(product(radials[i],radials[i]),2),mom(mul(a,a),[0,0,0])));
let prod=orb.map(([i,a])=>orb.map(([j,b])=>({key:[i,j].sort().join(','),r:product(radials[i],radials[j]),feat:powers.map(p=>p.map(v=>mom(mul(a,b),v.k)))})));
for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(C(M(int(prod[i][j].r,2),prod[i][j].feat[0][0]),q(0)))throw Error('orthogonal '+i+','+j);
function ang(a,b,l){return sum(leg[l].map(([m,w])=>M(w,sum(powers[m].map((v,k)=>M(v.c,M(a.feat[m][k],b.feat[m][k])))))))}


function orientMonomial(a,b,R,S){let z=q(0);for(let j=0;j<=R;j++)z=A(z,M(q(choose(R,j)),M(I(j+S,A(a,b)),I(R-j,a))));return z}
function orientKernel(a,b,l,p){let z=q(0);for(let [m,coef] of leg[l])for(let i=0;i<=m;i++)for(let j=0;j<=m-i;j++){let k=m-i-j, h=p+2+2*k; // r^(2i) s^(2j) u^(2k)
let multin=fact(m)/(fact(i)*fact(j)*fact(k)), factor=M(M(q(2*l+1,2n**BigInt(m+1)),coef),q((k%2?-1n:1n)*multin,h));for(let v=1;v<=h;v+=2){let fac=M(factor,q(2n*choose(h,v)));for(let ai=0;ai<a.p.length;ai++)for(let bi=0;bi<b.p.length;bi++){if(!a.p[ai][0]||!b.p[bi][0])continue;let R=ai+1-m+2*i+h-v,S=bi+1-m+2*j+v;if(R<0||S<0)throw Error('negative exponent');z=A(z,M(M(fac,M(a.p[ai],b.p[bi])),orientMonomial(a.b,b.b,R,S)))}}}
return z}
function kernel(a,b,l,p){return A(orientKernel(a,b,l,p),orientKernel(b,a,l,p))}
let pairs=Array.from({length:196},(_,i)=>[Math.floor(i/14),i%14]).concat(Array.from({length:16},(_,i)=>[[0,14+i],[14+i,0]]).flat()),G=pairs.map(([i,j])=>M(norm[i],norm[j]));
let res={};for(let p=0;p<=4;p++){let vals=pairs.map(([i,j])=>{let a=prod[i][0],b=prod[j][0],v=q(0);for(let l=0;l<=4;l++){let w=ang(a,b,l);if(w[0])v=A(v,M(w,kernel(a.r,b.r,l,p)))}return v});res[p]=vals.map(x=>x.join('/'))}
let fmt=x=>x.join('/');return {norm:norm.map(fmt),G:G.map(fmt),pairs,overlaps:res}
}
function certificate(pair,sol,chi,poly){
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a},f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error('zero');let d=gcd(a,b);return[a/d,b/d]},P=s=>f(...s.split('/')),A=(a,b)=>f(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),S=(a,b)=>A(a,[-b[0],b[1]]),M=(a,b)=>f(a[0]*b[0],a[1]*b[1]),D=(a,b)=>f(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],sum=v=>v.reduce(A,f(0)),str=x=>x.join('/'),fact=n=>{let v=1n;for(let i=2n;i<=BigInt(n);i++)v*=i;return v};
function assert(v,m){if(!v)throw Error(m)}
assert(pair.pairs.length===228&&pair.G[0]==='1/16','pair geometry');assert(poly.pairs.every((p,i)=>p.join()===pair.pairs[i].join())&&chi.pairs.every((p,i)=>p.join()===pair.pairs[i].join()),'cross pair match');assert(poly.G.every((g,i)=>g===pair.G[i]&&g===chi.G[i]),'metric match');
assert(poly.overlaps[0].every((x,i)=>x===(i===0?'1/16':'0/1')),'p0 control');assert(poly.overlaps[1].every((x,i)=>x===pair.D[i][0]),'distance column control');
const x=sol[1];assert(x.cap===228&&x.component===46,'exact old solve');const w=Array(228).fill(f(0));for(let j=0;j<x.idx.length;j++)w[x.idx[j]]=P(x.q[j]);
for(let i=0;i<228;i++)assert(cmp(sum(w.map((v,j)=>M(v,P(pair.D[i][j])))),P(poly.overlaps[0][i]))===0n,'exact full D-residual');
const ps=[-1,1,2,3],c=ps.map(p=>(p===-1?chi.chi:poly.overlaps[p]).map(P)),b=ps.map(p=>poly.overlaps[p+1].map(P)),g=pair.G.map(P);
function moment(p){assert(p>=-2,'moment domain');let r=M(f(15,64),M(S(f(1,p+3),f(1,3*(p+5))),f(fact(p+5),fact(5))));return p>=0?D(r,f(2n**BigInt(p))):M(r,f(2n**BigInt(-p)))}
assert(str(moment(0))==='1/16'&&str(moment(-1))==='5/128'&&str(moment(-2))==='1/24','analytic moment controls');
for(let i=0;i<4;i++)assert(cmp(c[i][0],moment(ps[i]))===0n&&cmp(b[i][0],moment(ps[i]+1))===0n,'moment check');
const R=ps.map((p,i)=>M(f(4),S(c[i][0],sum(b[i].map((v,j)=>M(v,w[j]))))));
const Q=ps.map((p,i)=>ps.map((q,j)=>S(moment(p+q),sum(g.map((v,k)=>D(M(c[i][k],c[j][k]),v))))));
const N=Q.map((r,i)=>r.map((q,j)=>S(M(f(2),q),M(R[i],R[j]))));
let E=N.map(r=>r.map(x=>x.slice())),piv=[];for(let i=0;i<4;i++){let p=E[i][i];assert(p[0]>0n,'SPD pivot');piv.push(p);for(let j=i+1;j<4;j++)for(let k=i+1;k<4;k++)E[j][k]=S(E[j][k],D(M(E[j][i],E[i][k]),p));}
const frac=P(sol[1].diagonal),r=S(f(5,8),frac),s=M(f(1,16),r);assert(cmp(R[0],D(r,f(4)))===0n,'ideal inverse overlap');assert(cmp(D(M(R[0],R[0]),s),r)===0n,'uncompensated saturation identity');
const bound=M(f(3),frac),n5=A(f(-459,50),bound),target=f(-7492682587325n,1000000000000n),uncomp=A(f(-459,50),M(f(3),f(5,8)));
assert(cmp(n5,target)<0n&&cmp(uncomp,target)>0n,'negative control');
let tick=x=>{let t=x[0]*10n**12n,n=t/x[1];return [String(n-(t<0n&&t%x[1]!==0n?1n:0n)),String(n+(t>0n&&t%x[1]!==0n?1n:0n))]};
return {ps,R:R.map(str),Q:Q.map(r=>r.map(str)),N:N.map(r=>r.map(str)),piv:piv.map(str),pivTick:piv.map(tick),oldCoreReserve:str(frac),uncompensatedIdealCoreReserve:'5/8',n5SurrogateCeilingTick:tick(n5),uncompensatedN5ControlTick:tick(uncomp),target:str(target),exactResidualRows:228,exactCrossRows:5*228}
}
const fs=require('fs'),pair=JSON.parse(fs.readFileSync(process.argv[2],'utf8')),old=JSON.parse(fs.readFileSync(process.argv[3],'utf8'));
const chi=inverseCross(),poly=polynomialCross();
console.log(JSON.stringify({inverseCross:chi,polynomialCross:poly,results:certificate(pair,old,chi,poly)},null,2));
