const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);while(b)[a,b]=[b,a%b];return a},q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},P=s=>q(...s.split('/')),A=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),N=a=>[-a[0],a[1]],S=(a,b)=>A(a,N(b)),M=(a,b)=>q(a[0]*b[0],a[1]*b[1]),D=(a,b)=>q(a[0]*b[1],a[1]*b[0]),C=(a,b)=>a[0]*b[1]-b[0]*a[1],pow=(a,n)=>q(a[0]**BigInt(n),a[1]**BigInt(n)),sum=x=>x.reduce(A,q(0)),fact=n=>{let f=1n;for(let i=2;i<=n;i++)f*=BigInt(i);return f},I=(n,a)=>D(q(fact(n)),pow(a,n+1)),bin=(n,k)=>q(fact(n),fact(k)*fact(n-k)),fl=(x,t=10n**12n)=>{let v=x[0]*t;return v/x[1]-(v<0n&&v%x[1]?1n:0n)},val=x=>({exact:x.join('/'),ticks:[String(fl(x)),String(-fl(N(x)))]});
function ck(x,m){if(!x)throw Error(m)}
const poly=(p,q0)=>{let x=Array(p.length+q0.length-1).fill(q(0));for(let i=0;i<p.length;i++)for(let j=0;j<q0.length;j++)x[i+j]=A(x[i+j],M(p[i],q0[j]));return x},mul=(p,r)=>({p:poly(p.p,r.p),a:A(p.a,r.a)}),integ=(p,k)=>sum(p.p.map((v,i)=>M(v,I(i+k,p.a)))),der=p=>({a:p.a,p:p.p.map((v,i)=>S(M(p.p[i+1]||q(0),q(i+1)),M(p.a,v)))});
function ionTrial(){let a=q(37,10),b=q(27,20),f={a,p:[q(1)]},g={a:b,p:[q(1),D(N(A(a,b)),q(3))]},ff=mul(f,f),gg=mul(g,g),fg=mul(f,g),nf=integ(ff,2),ng=integ(gg,2);ck(integ(fg,2)[0]===0n,'orthogonal');
let e=(x,n)=>D(S(M(q(1,2),integ(mul(der(x),der(x)),2)),M(q(4),integ(mul(x,x),1))),n);
function ord(p,r){let s=q(0);for(let i=0;i<p.p.length;i++)for(let j=0;j<r.p.length;j++){let m=j+1;for(let k=0;k<=m;k++)s=A(s,M(M(p.p[i],r.p[j]),M(bin(m,k),M(I(i+2+k,A(p.a,r.a)),I(m-k,r.a)))))}return s}
let coul=(p,r)=>A(ord(p,r),ord(r,p)),Jff=D(coul(ff,ff),pow(nf,2)),Jfg=D(coul(ff,gg),M(nf,ng)),Kfg=D(coul(fg,fg),M(nf,ng));
return S(sum([M(q(2),e(f,nf)),e(g,ng),Jff,M(q(2),Jfg)]),Kfg)}
function binding(){
let Z=q(4),coeff=[q(1),M(q(2),Z),M(q(4,3),pow(Z,2))],meanD=M(D(pow(Z,3),q(2)),sum(coeff.map((c,j)=>M(c,D(q(fact(j+3)),pow(M(q(2),Z),j+4))))));ck(C(meanD,q(35,64))===0n,'distance');
let reserve=D(q(1),meanD),L2=A(q(-16),reserve),U2=q(-27,2),U3=ionTrial();ck(C(U2,q(-8))<0n&&C(U3,L2)<0n&&C(U3,q(-12))<0n,'ion');
let R=q(62),w=q(36),k=1,B=A(R,M(q(k+1),w)),W=q(85),cost=D(q(15,4),pow(w,2)),delta=S(S(L2,D(q(4),R)),U3),rho=D(cost,delta),tau=pow(rho,k);ck(delta[0]>0n&&rho[0]>0n&&C(rho,q(1,6))<0n,'tail');
let coreError=D(M(cost,tau),S(q(1),tau)),valence=S(D(q(5),pow(W,2)),D(q(1),A(B,D(W,q(2))))),relBinding=N(A(coreError,valence));ck(C(relBinding,q(4,1000))>0n,'gap');
let ionizationUpper=S(U3,q(-153,10)),B1=q(134),base=M(M(q(12,5),cost),B1);ck(C(base,q(3))<0n&&C(A(B1,q(36)),M(q(2),B1))<0n,'Rydberg induction');
let uniform=[1,2,3,5,10].map(n=>({n,B:98+36*n,margin:val(q(1,2n*BigInt(98+36*n)*2n**BigInt(n))),states:4*n}));
let shortW=q(20),shortValence=S(D(q(5),pow(shortW,2)),D(q(1),A(B,D(shortW,q(2))))),shortMargin=N(A(coreError,shortValence)),badDelta=S(S(L2,D(q(4),q(47))),U3);ck(shortMargin[0]<0n&&badDelta[0]<0n,'controls');
return {meanD:val(meanD),reserve:val(reserve),L2:val(L2),U2:val(U2),U3:val(U3),ionGap:val(S(L2,U3)),quartetSeparation:val(S(q(-12),U3)),R:62,w:36,k,B:134,W:85,cost:val(cost),delta:val(delta),rho:val(rho),tau:val(tau),coreError:val(coreError),valence:val(valence),relBinding:val(relBinding),ionizationUpper:val(ionizationUpper),uniformBase:val(base),uniform,controls:{shortW:20,shortMargin:val(shortMargin),badR:47,badDelta:val(badDelta)}}
}
console.log(JSON.stringify(binding(),null,2));