function verifyBeRydberg(){
const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let x=a<0n?-a:a,y=b;while(y){[x,y]=[y,x%y]};return[a/x,b/x]},A=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),N=a=>[-a[0],a[1]],S=(a,b)=>A(a,N(b)),M=(a,b)=>F(a[0]*b[0],a[1]*b[1]),D=(a,b)=>F(a[0]*b[1],a[1]*b[0]),C=(a,b)=>a[0]*b[1]-b[0]*a[1],pow=(a,k)=>F(a[0]**BigInt(k),a[1]**BigInt(k)),sum=v=>v.reduce(A,F(0)),fact=k=>{let x=1n;for(let i=2;i<=k;i++)x*=BigInt(i);return x},I=(k,a)=>D(F(fact(k)),pow(a,k+1)),fmt=a=>a.join("/"),T=10n**12n,fl=a=>a[0]*T/a[1]-(a[0]<0n&&a[0]*T%a[1]!==0n?1n:0n),ce=a=>-fl(N(a));
function assert(x,m){if(!x)throw Error(m)}
function conv(a,b){let z=Array(a.length+b.length-1).fill(F(0));for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]=A(z[i+j],M(a[i],b[j]));return z}
const prod=(a,b)=>({a:A(a.a,b.a),p:conv(a.p,b.p)}),integr=(a,k)=>sum(a.p.map((x,i)=>M(x,I(i+k,a.a)))),der=a=>({a:a.a,p:a.p.map((v,i)=>S(M(a.p[i+1]||F(0),F(i+1)),M(a.a,v)))});
function lowerOrdered(i,j,a,b){ // inner radius≤outer, integrate inner complete minus Gamma tail
 assert(i>=0&&j>=0,"powers");let r=F(0);for(let k=0;k<=i;k++)r=A(r,M(D(F(fact(i),fact(k)),pow(a,i-k+1)),I(j+k,A(a,b))));return S(M(I(i,a),I(j,b)),r)
}
const Z=4n,lambda=F(8),radNorm=I(2,lambda);
// Angular average distance d for ordered r<=s: s+r²/(3s); normalized pair radius weights.
let mean=D(M(F(2),A(lowerOrdered(2,3,lambda,lambda),M(F(1,3),lowerOrdered(4,1,lambda,lambda)))),pow(radNorm,2));
assert(fmt(mean)==="35/64","mean");
let L2=S(F(-16),F(0));L2=A(L2,D(F(1),mean));assert(fmt(L2)==="-496/35","L2");
let f={a:F(37,10),p:[F(1)]},g={a:F(27,20),p:[F(1),F(-101,60)]},ff=prod(f,f),gg=prod(g,g),fg=prod(f,g),nf=integr(ff,2),ng=integr(gg,2);
assert(integr(fg,2)[0]===0n,"orthogonality");
function h(x,n){let dx=der(x),ddx=der(dx),kin=M(F(-1,2),A(integr(prod(x,ddx),2),M(F(2),integr(prod(x,dx),1))));return D(S(kin,M(F(4),integr(prod(x,x),1))),n)}
function orderedCoul(a,b){let v=F(0);for(let i=0;i<a.p.length;i++)for(let j=0;j<b.p.length;j++)v=A(v,M(M(a.p[i],b.p[j]),lowerOrdered(i+2,j+1,a.a,b.a)));return v}
const coul=(a,b)=>A(orderedCoul(a,b),orderedCoul(b,a));
let hf=h(f,nf),hg=h(g,ng),Jff=D(coul(ff,ff),pow(nf,2)),Jfg=D(coul(ff,gg),M(nf,ng)),Kfg=D(coul(fg,fg),M(nf,ng)),U3=S(sum([M(F(2),hf),hg,Jff,M(F(2),Jfg)]),Kfg);
assert(fmt(U3)==="-72037252065909369/5053256320880800","U3");assert(C(U3,L2)<0n&&C(U3,F(-12))<0n,"bound ion/doublet");
let R=F(62),w=F(36),c=D(F(15),M(F(4),pow(w,2))),delta=S(S(L2,D(F(4),R)),U3),rho=D(c,delta);assert(C(delta,F(0))>0n&&C(rho,F(1,6))<0n,"tail");
let compactCost=D(M(c,rho),S(F(1),rho));let B=F(134),W=F(85),val=S(D(F(5),pow(W,2)),D(F(1),A(B,D(W,F(2))))),margin=N(A(compactCost,val));
assert(C(margin,F(0))>0n,"binding");
let cases=[];for(let n=1;n<=25;n++){let b=F(98+36*n),cost=D(M(F(6,5),c),F(6n**BigInt(n))),half=D(F(1),M(F(2),M(b,F(2n**BigInt(n)))));assert(C(cost,half)<0n,"all-n");let worst=N(D(F(1),M(F(2),M(b,F(2n**BigInt(n-1))))));cases.push({n,B:String(b[0]),costUpper12:String(ce(cost)),shellBoundUpper12:String(ce(worst)),marginLower12:String(fl(S(N(worst),cost)))})}
let base=M(M(F(12,5),c),F(134));assert(fmt(base)==="67/72"&&C(base,F(3))<0n,"base induction");
const u2=A(F(-16),F(5,2)),ionizationUpper=S(U3,F(-153,10)),shortMargin=N(A(compactCost,S(D(F(5),pow(F(20),2)),D(F(1),A(B,F(10)))))),badDelta=S(S(L2,D(F(4),F(47))),U3);
assert(C(u2,F(-8))<0n&&C(shortMargin,F(0))<0n&&C(badDelta,F(0))<0n,"controls");
const v=x=>({exact:fmt(x),ticks:[String(fl(x)),String(ce(x))]});
const uniform=[1,2,3,5,10].map(n=>({n,B:98+36*n,margin:v(F(1,2n*BigInt(98+36*n)*2n**BigInt(n))),states:4*n}));
let matches={meanD:v(mean),reserve:v(D(F(1),mean)),L2:v(L2),U2:v(u2),U3:v(U3),ionGap:v(S(L2,U3)),quartetSeparation:v(S(F(-12),U3)),R:62,w:36,k:1,B:134,W:85,cost:v(c),delta:v(delta),rho:v(rho),tau:v(rho),coreError:v(compactCost),valence:v(val),relBinding:v(margin),ionizationUpper:v(ionizationUpper),uniformBase:v(base),uniform,controls:{shortW:20,shortMargin:v(shortMargin),badR:47,badDelta:v(badDelta)}};
return {matches,ionIndependent:{nf:fmt(nf),ng:fmt(ng),hf:fmt(hf),hg:fmt(hg),Jff:fmt(Jff),Jfg:fmt(Jfg),Kfg:fmt(Kfg)},strongerFiniteNChecks:cases};
}
console.log(JSON.stringify(verifyBeRydberg(),null,2));
