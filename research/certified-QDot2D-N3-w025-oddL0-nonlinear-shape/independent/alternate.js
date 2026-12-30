function verify(input,author){
const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){let c=a%b;a=b;b=c}return a||1n},r=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},add=(a,b)=>r(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),mul=(a,b)=>r(a[0]*b[0],a[1]*b[1]),div=(a,b)=>r(a[0]*b[1],a[1]*b[0]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),pow=(a,n)=>r(a[0]**BigInt(n),a[1]**BigInt(n)),eq=(a,b)=>a[0]*b[1]===b[0]*a[1],st=a=>a.map(String),F=n=>{let v=1n;for(let i=2;i<=n;i++)v*=BigInt(i);return v},test=(q,m)=>{if(!q)throw Error(m)},parse=s=>{let [a,b='']=String(s).split('.');return r(a+b,10n**BigInt(b.length))};
function polyAdd(a,b){let c=new Map(a);for(let[k,v]of b)c.set(k,add(c.get(k)||r(0),v));return c}
function polyScale(a,k){return new Map([...a].map(([i,v])=>[i,mul(v,k)]))}
function polyMul(a,b){let c=new Map;for(let [i,v]of a)for(let[j,w]of b){let [x,y]=i.split(',').map(Number),[u,z]=j.split(',').map(Number),k=(x+u)+','+(y+z);c.set(k,add(c.get(k)||r(0),mul(v,w)))}return c}
let p2=new Map([['2,0',r(3,8)],['0,2',r(3,8)]]),p3=new Map([['3,0',r(3,32)],['1,2',r(-9,32)]]),p4=polyScale(polyMul(p2,p2),r(1,2)),p5=polyScale(polyMul(p2,p3),r(5,6));
let pol=[p2,p3,p4,p5],coeff=[r(3,2),r(-5,2),r(35,8),r(-63,8)],G=pol.reduce((s,p,i)=>polyAdd(s,polyScale(p,coeff[i])),new Map),G2=polyMul(G,G);
function moment(k){let [i,j]=k.split(',').map(Number);if(i%2||j%2)return r(0);let a=i/2,b=j/2;return r(6n*F(i)*F(j)*F(a+b+1),F(a)*F(b)*F(i+j+3))}
function avg(p){return [...p].reduce((s,[k,v])=>add(s,mul(v,moment(k))),r(0))}
function checkPoly(p,ar){let seen=new Set;for(let [k,n,d,m,e] of ar){test(eq(p.get(k)||r(0),r(n,d))&&eq(moment(k),r(m,e)),'shape '+k);seen.add(k);}for(let [k,v]of p)test(seen.has(k)||v[0]===0n,'missing monomial '+k)}
for(let i=0;i<4;i++)checkPoly(pol[i],author.shape.p[i][1]);checkPoly(G,author.shape.g);checkPoly(G2,author.shape.g2);let mu=avg(G),m2=avg(G2),varG=sub(m2,pow(mu,2));for(let [a,b]of [[mu,author.shape.mu],[m2,author.shape.mu2],[varG,author.shape.variance]])test(eq(a,r(...b)),'shape moment');
test(1659n**2n*2n*10000n>57n**2n*4096n**2n&&210n**2n-4n*945n*20n<0n,'pointwise');
const S=10n**140n,T=10n**15n,fl=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ce=(a,b)=>-fl(-a,b),I=a=>[fl(a[0]*S,a[1]),ce(a[0]*S,a[1])],A=(a,b)=>[a[0]+b[0],a[1]+b[1]],minus=a=>[-a[1],-a[0]],DIF=(a,b)=>A(a,minus(b)),M=(a,b)=>{let v=a.flatMap(x=>b.map(y=>x*y));return[fl(v.reduce((a,b)=>a<b?a:b),S),ce(v.reduce((a,b)=>a>b?a:b),S)]},D=(a,b)=>{test(b[0]>0n,'div');let l=a.flatMap(x=>b.map(y=>fl(x*S,y))),h=a.flatMap(x=>b.map(y=>ce(x*S,y)));return[l.reduce((a,b)=>a<b?a:b),h.reduce((a,b)=>a>b?a:b)]},sc=(a,n)=>n>=0n?[a[0]*n,a[1]*n]:[a[1]*n,a[0]*n],Z=I(r(0)),one=I(r(1)),ticks=a=>[String(fl(a[0]*T,S)),String(ce(a[1]*T,S))],isqrt=n=>{let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(b-a>1n){let k=(a+b)>>1n;if(k*k<=n)a=k;else b=k}return a},sqrt=a=>{let lo=isqrt(a[0]*S),hi=isqrt(a[1]*S);return[lo,hi*hi===a[1]*S?hi:hi+1n]};
function atan(k){let z=Z;for(let j=0;j<=210;j++)z=A(z,I(r(j%2?-1:1,BigInt(2*j+1)*BigInt(k)**BigInt(2*j+1))));return[z[0]-I(r(1,423n*BigInt(k)**423n))[1],z[1]]}
let pi=DIF(sc(atan(5),16n),sc(atan(239),4n)),lam0=sqrt(I(r(72))),p0=I(r(57,50)),pg=sqrt(I(r(8))),omega=I(r(1,4)),t=r(152,40),as=input.a.map(parse),qs=input.q.map(BigInt),cache=new Map;
function momentR(s,k){let key=s.join(',')+':'+k;if(cache.has(key))return cache.get(key);let x;if(k%2===0){let j=k/2;x=I(div(r(F(j),2),pow(s,j+1)))}else{let j=(k-1)/2,df=1n;for(let i=1;i<=k;i+=2)df*=BigInt(i);x=M(sqrt(D(pi,I(s))),I(div(r(df,2n**BigInt(j+2)),pow(s,j+1))))}cache.set(key,x);return x;}
function trial(lam,C,ar){let N=Z,H=Z,H2=Z;for(let i=0;i<20;i++)for(let j=i;j<20;j++){let a=as[i],b=as[j],s=add(a,b),w=qs[i]*qs[j]*(i===j?1n:2n),I4=momentR(s,4),I5=momentR(s,5),I6=momentR(s,6),I8=momentR(s,8);
let h=A(A(sc(I4,18n),M(I(mul(r(-6),s)),I6)),A(M(I(add(mul(r(4),mul(a,b)),r(1,4))),I8),M(lam,I5))); // integration by parts gradient
let ca=I(mul(r(16),a)),cb=I(mul(r(16),b)),da=I(sub(r(1,4),mul(r(4),pow(a,2)))),db=I(sub(r(1,4),mul(r(4),pow(b,2))));
let hh=A(A(M(M(lam,lam),I4),M(M(lam,A(ca,cb)),I5)),A(M(M(ca,cb),I6),A(M(M(lam,A(da,db)),momentR(s,7)),A(M(A(M(ca,db),M(cb,da)),I8),M(M(da,db),momentR(s,10))))));
N=A(N,sc(I6,w));H=A(H,sc(h,w));H2=A(H2,sc(hh,w));}
test(N[0]>0n,'N');let mean=D(H,N),v=DIF(D(H2,N),M(mean,mean)),c=DIF(I(r(1,4)),M(lam,I(div(r(1,2),pow(t,3))))),pole=A(sc(sqrt(c),12n),M(lam,I(div(r(3,2),t)))),gap=pole[0]-mean[1];test(c[0]>0n&&gap>0n&&v[1]>0n,'temple');let low=mean[0]-ce(v[1]*S,gap),phys=M(omega,DIF(A(one,[low,low]),C)),ray=M(omega,DIF(A(one,mean),C));
function overlap(a,b){let q=10n**15n;test(a[0]<=BigInt(b[1])*q&&a[1]>=BigInt(b[0])*q,'moment enclosure')}
for(let [a,b]of [[N,ar.norm],[H,ar.H],[H2,ar.H2],[c,ar.tangentC]])overlap(a,b);
let result={norm:st(N),H:st(H),H2:st(H2),mean:ticks(mean),variance:ticks(v),pole:ticks(pole),gap:String(fl(gap*T,S)),temple:String(fl(low*T,S)),physLower:String(fl(phys[0]*T,S)),comparisonRayleigh:ticks(ray)};
for(let k of ['mean','variance','pole','gap','temple','physLower','comparisonRayleigh'])test(JSON.stringify(result[k])===JSON.stringify(ar[k]),'tick '+k);
return result;}
let control=trial(lam0,Z,author.radial.control),oldmu=r(2,5),oldv=r(12,175),oldC=I(mul(pow(r(57,50),2),r(19,2800))),old=trial(A(lam0,M(p0,I(oldmu))),oldC,author.radial.old.trial);
let Cg=I(mul(r(1,2),add(varG,div(pow(mu,2),r(4))))),nonlinear=trial(A(lam0,M(pg,I(mu))),Cg,author.radial.nonlinear.trial);
let l=BigInt(nonlinear.physLower),o=BigInt(old.physLower),U=2038908092529639n;test(l-U>=1000000000000n&&l-o>=6363396328790n,'gates');
return{shape:{mu:st(mu),mu2:st(m2),variance:st(varG),G:[...G].map(([k,v])=>[k,...st(v),...st(moment(k))]),G2:[...G2].map(([k,v])=>[k,...st(v),...st(moment(k))])},control,old,nonlinear,margin:String(l-U),gain:String(l-o),scale:String(S),pairEquivalent:1200};
}
if(typeof require==='function'&&require.main===module){let fs=require('fs');console.log(JSON.stringify(verify(...process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')))),null,2));}
