function beTrial(){
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]}
const A=(x,y)=>q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),S=(x,y)=>A(x,[-y[0],y[1]]),M=(x,y)=>q(x[0]*y[0],x[1]*y[1]),D=(x,y)=>q(x[0]*y[1],x[1]*y[0]),C=(x,y)=>x[0]*y[1]-y[0]*x[1],pow=(x,n)=>q(x[0]**BigInt(n),x[1]**BigInt(n)),sum=v=>v.reduce(A,q(0)),fact=n=>{let r=1n;for(let i=2n;i<=BigInt(n);i++)r*=i;return r},choose=(n,k)=>fact(n)/(fact(k)*fact(n-k)),I=(n,a)=>D(q(fact(n)),pow(a,n+1));
function pmul(x,y){let z=Array(x.length+y.length-1).fill(q(0));for(let i=0;i<x.length;i++)for(let j=0;j<y.length;j++)z[i+j]=A(z[i+j],M(x[i],y[j]));return z}
function der(a){let p=a.p,out=p.map((v,i)=>S(i+1<p.length?M(q(i+1),p[i+1]):q(0),M(a.b,v)));return {p:out,b:a.b}}
function product(a,b){return {p:pmul(a.p,b.p),b:A(a.b,b.b)}}
function int(a,n){return sum(a.p.map((v,i)=>M(v,I(i+n,a.b))))}
function ordered(a,b){let out=[]; // r=x, s=x+y, r<s; integrand r²s
for(let i=0;i<a.p.length;i++)for(let j=0;j<b.p.length;j++)for(let k=0;k<=j+1;k++)out.push(M(M(a.p[i],b.p[j]),M(q(choose(j+1,k)),M(I(i+2+k,A(a.b,b.b)),I(j+1-k,b.b)))));return sum(out)}
const coul=(a,b)=>A(ordered(a,b),ordered(b,a));
function trial(a,b){let f={p:[q(1)],b:a},g={p:[q(1),D(A(a,b),q(-3))],b:b};let F=product(f,f),G=product(g,g),X=product(f,g),nf=int(F,2),ng=int(G,2);if(C(int(X,2),q(0)))throw Error("orthogonal");
let e1=D(S(D(int(product(der(f),der(f)),2),q(2)),M(q(4),int(F,1))),nf),e2=D(S(D(int(product(der(g),der(g)),2),q(2)),M(q(4),int(G,1))),ng),J11=D(coul(F,F),pow(nf,2)),J22=D(coul(G,G),pow(ng,2)),J12=D(coul(F,G),M(nf,ng)),K12=D(coul(X,X),M(nf,ng)),E=S(A(A(M(q(2),A(e1,e2)),A(J11,J22)),M(q(4),J12)),M(q(2),K12));
return Object.fromEntries(Object.entries({a,b,nf,ng,e1,e2,J11,J22,J12,K12,E}).map(([k,v])=>[k,v.join('/')]))}
let rows=[];for(let a=30;a<=42;a++)for(let b=5;b<=15;b++)rows.push(trial(q(a,10),q(b,10)));
const parse=s=>q(...s.split("/"));rows.sort((a,b)=>{let c=C(parse(a.E),parse(b.E));return c<0n?-1:c>0n?1:0});return{best:rows[0],control:trial(q(4),q(2)),screen:rows.slice(0,5),n:rows.length}}

function shellReserve(N,Z,U,L){
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;function q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]}
const A=(x,y)=>q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),S=(x,y)=>A(x,[-y[0],y[1]]),M=(x,y)=>q(x[0]*y[0],x[1]*y[1]),D=(x,y)=>q(x[0]*y[1],x[1]*y[0]),C=(x,y)=>x[0]*y[1]-y[0]*x[1],max=(x,y)=>C(x,y)>0n?x:y,min=(x,y)=>C(x,y)<0n?x:y,z=q(0),one=q(1),P=s=>q(...String(s).split('/')),choose2=n=>q(n*(n-1)/2);
U=P(U);L=P(L);let candidates=[];
function reserve(r1,r2){if(C(M(S(r1,q(3,2)),S(r2,q(6))),q(2048,6561))<0n||C(r1,q(3,2))<0n||C(r2,q(6))<0n)throw Error('radius PSD');
let w11=D(q(Z),M(q(2),r1)),w12=D(q(Z),A(r1,r2)),w22=D(q(Z),M(q(2),r2)),f=[];
for(let c=0;c<=2;c++){let terms=[];for(let v=0;v<=N-c;v++){let E=A(A(A(q(-Z*Z*c,2),q(-Z*Z*v,8)),q(-Z*Z*(N-c-v),18)),A(A(M(choose2(c),w11),M(q(c*v),w12)),M(choose2(v),w22)));terms.push({v,E})}f.push({c,terms,min:terms.map(x=>x.E).reduce(min)})}
let no=min(f[0].min,f[1].min),both=f[2].min,d= max(z,D(S(no,U),S(no,both))),empty=max(z,D(S(f[0].min,U),S(f[0].min,both))),emptyUpper=min(one,D(S(U,both),S(f[0].min,both))),cmin=max(z,D(S(f[0].min,U),max(S(f[0].min,f[1].min),D(S(f[0].min,f[2].min),q(2))))),quint= no,quintProb=min(one,D(S(U,L),S(quint,L)));
return {r1,r2,w11,w12,w22,f,no,both,d,emptyUpper,cmin,quint,quintProb,coreSingleUpper:S(one,d),coreSpin2Upper:M(q(3,4),S(one,d)),saturatedGap:S(no,U),energyNonwin:C(both,L)<0n}}
for(let i=1;i<=64;i++){let t=q(i,32),r1=A(q(3,2),t),r2=A(q(6),D(q(2048,6561),t));candidates.push(reserve(r1,r2))}
let best=candidates.reduce((a,b)=>C(a.d,b.d)>=0n?a:b),simple=reserve(q(2),q(53,8)),bareNo=q(-Z*Z*(N+3),8),bareBoth=q(-Z*Z*(N+6),8),bare=max(z,D(S(bareNo,U),S(bareNo,bareBoth))),core=max(z,D(S(bareNo,U),S(bareNo,A(bareBoth,q(16*Z,35)))));let f=x=>Array.isArray(x)&&x.length===2&&typeof x[0]==='bigint'?x.join('/'):Array.isArray(x)?x.map(f):x&&typeof x==='object'?Object.fromEntries(Object.entries(x).map(([k,v])=>[k,f(v)])):x;
let energyBest=candidates.reduce((a,b)=>C(a.both,b.both)>=0n?a:b);return f({N,Z,U,L,bareNo,bareBoth,bare,core,best,simple,screen:candidates.length,energyBest,energyScreenWins:candidates.filter(x=>C(x.both,L)>0n).length})}

function radialControls(){// all dimensionless at Z=1, radial polynomials times exponential, angular orthonormal
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;function Q(a,b=1n){a=BigInt(a);b=BigInt(b);let g=gcd(a,b);return[a/g,b/g]}
const M=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),A=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),P=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n)),I=(k,a)=>{let f=1n;for(let i=2n;i<=BigInt(k);i++)f*=i;let z=P(a,k+1);return Q(f*z[1],z[0])};
let a=Q(3,2),S=A(M(Q(2),I(2,a)),M(Q(-1),I(3,a))),cross=A(M(Q(2),I(3,a)),M(Q(-1),I(4,a))),cross2=M(M(cross,cross),Q(1,2));
let r1=M(Q(4),I(3,Q(2))),r2=M(Q(1,8),A(A(M(Q(4),I(3,Q(1))),M(Q(-4),I(4,Q(1)))),I(5,Q(1)))),rp=M(Q(1,24),I(5,Q(1)));
if(S[0]!==0n||cross2.join('/')!=='2048/6561'||r1.join('/')!=='3/2'||r2.join('/')!=='6/1'||rp.join('/')!=='5/1')throw Error('radial');
return{overlap:S.join('/'),crossSquared:cross2.join('/'),r1:r1.join('/'),r2s:r2.join('/'),r2p:rp.join('/'),unmodifiedDiagonalFails:true}
}