
function h4Charged(){
const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a},Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error('den');if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),pow=(a,k)=>Q(a[0]**BigInt(k),a[1]**BigInt(k)),cmp=(a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0,min=(a,b)=>cmp(a,b)<0?a:b,zero=Q(0),one=Q(1),str=a=>a.map(String).join('/'),fact=n=>{let z=1n;for(let i=2;i<=n;i++)z*=BigInt(i);return z},bin=(n,k)=>fact(n)/(fact(k)*fact(n-k)),F=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),C=(a,b)=>-F(-a,b);
let Padd=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>add(a[i]||zero,b[i]||zero)),Psc=(a,k)=>a.map(x=>mul(x,k)),Pmul=(a,b)=>{let z=Array(a.length+b.length-1).fill(zero);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]=add(z[i+j],mul(a[i],b[j]));return z},Ppow=(a,n)=>{let z=[one];for(let j=0;j<n;j++)z=Pmul(z,a);return z},Pval=(p,t)=>p.reduce((s,x,i)=>add(s,mul(x,pow(t,i))),zero);
function vpoly(r,a){let out=[div(Q(6,5),a)];for(let [k,c]of [[2,Q(-1,2)],[3,Q(3,16)],[5,Q(-1,160)]])out=Padd(out,Psc(Ppow(r,k),div(c,pow(a,k+1))));return out}
function U(r,a){return cmp(r,mul(Q(2),a))>=0?zero:sub(div(one,r),Pval(vpoly([r],a),zero))}
function bern(p,l,h,n){let c=Array(n+1).fill(zero),d=sub(h,l);for(let j=0;j<p.length;j++)for(let k=0;k<=j;k++)c[k]=add(c[k],mul(p[j],mul(Q(bin(j,k)),mul(pow(l,j-k),pow(d,k)))));return c.map((_,i)=>{let z=zero;for(let k=0;k<=i;k++)z=add(z,mul(c[k],Q(bin(i,k),bin(n,k))));return z})}
let all=[];for(let rr of [10,15]){let R=Q(rr),L=Q(rr,2),a=rr===10?Q(6):Q(17,2),v0=div(Q(6,5),a),ur=U(R,a),outFloor=neg(mul(Q(2),add(U(L,a),ur))),cut=div(sub(mul(Q(2),a),R),L),pw=[];
for(let p=1;p<=6;p++){let w=Array(p+1).fill(zero);w[0]=one;w[p]=Q(-1);let wp=w.slice(1).map((x,i)=>mul(x,Q(i+1))),wminus=w.slice(1),B=Padd(Padd(Psc(wp,div(one,mul(Q(2),L))),Psc(wminus,div(one,L))),Psc(Pmul(w,w),Q(-1,2)));B=Padd(B,vpoly([zero,L],a));let minus=[R,neg(L)],plus=[R,L],parts=[];let minR=outFloor;
for(let region=0;region<2;region++){let ll=region===0?zero:cut,hh=region===0?cut:one,V=Padd(B,vpoly(minus,a)),D=minus,num;
if(region===0){V=Padd(V,vpoly(plus,a));D=Pmul(minus,plus);num=Padd(Pmul(V,D),Psc(Padd(minus,plus),Q(-1)))}else num=Padd(Pmul(V,D),[Q(-1)]);
let n=Math.max(num.length,D.length)-1,mn=null,where=null;
for(let k=0;k<64;k++){let l=add(ll,mul(sub(hh,ll),Q(k,64))),h=add(ll,mul(sub(hh,ll),Q(k+1,64))),xx=bern(num,l,h,n),yy=bern(D,l,h,n);for(let j=0;j<=n;j++){if(cmp(yy[j],zero)<=0)throw Error('positive denom');let z=div(xx[j],yy[j]);if(mn===null||cmp(z,mn)<0){mn=z;where=[k,j]}}}minR=min(minR,mn);parts.push({region,n,min:str(mn),where,num:num.map(str),den:D.map(str)})}
let j=-F(minR[0]*1000n,minR[1]);if(j<300n)j=300n;let pass=j<=550n,lam=Q(-j,1000);if(pass&&cmp(lam,minR)>0)throw Error('grid');pw.push({p,j:String(j),pass,lambda:str(lam),raw:str(minR),parts})}
let best=pw.filter(x=>x.pass).reduce((a,b)=>BigInt(a.j)<=BigInt(b.j)?a:b),lam=Q(-BigInt(best.j),1000),floors=[];
for(let n=0;n<=4;n++){let raw=add(add(mul(Q(n),lam),mul(Q(3),ur)),neg(mul(Q(n+4,2),v0))); // compact square with 4 fixed charges, n electrons
floors.push({n,raw:str(raw),tick:String(F(raw[0]*10n**12n,raw[1]))})}
all.push({R:rr,a:str(a),L:str(L),v0:str(v0),U_R:str(ur),outside:str(outFloor),cut:str(cut),pw,best:best.p,floors})}
return all}

function compactH4(floors){const R=10n**100n,T=10n**12n,F=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),C=(a,b)=>-F(-a,b),iv=(a,b=1n)=>[F(a*R,b),C(a*R,b)],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),scale=(a,k,d=1n)=>k>=0n?[F(a[0]*k,d),C(a[1]*k,d)]:neg(scale(a,-k,d)),mul=(a,b)=>{let z=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((a,b)=>a<b?-1:a>b?1:0);return[F(z[0],R),C(z[3],R)]},div=(a,b)=>{if(b[0]<=0n)throw Error('norm');return mul(a,[F(R*R,b[1]),C(R*R,b[0])])},fac=n=>{let z=1n;for(let k=2;k<=n;k++)z*=BigInt(k);return z};
function expMinus(x){let term=iv(1n),s=term;for(let j=1n;j<=160n;j++){term=scale(mul(term,x),1n,j);s=add(s,term)}let next=scale(mul(term,x),1n,161n);s[1]+=2n*next[1];return[F(R*R,s[1]),C(R*R,s[0])]}
function tail(n,r2){let x=iv(r2),t=iv(1n),sum=t;for(let j=1;j<=n;j++){t=scale(mul(t,x),1n,BigInt(j));sum=add(sum,t)}return scale(mul(expMinus(x),sum),fac(n),2n**BigInt(n+1))}
function J(n,a,b){return sub(tail(n,a),tail(n,b))}
let out=[];for(let x of floors){let rr=BigInt(x.R),rows=[];for(let W of [1n,2n]){let s=rr-2n*W,N0=J(2,0n,s),m2=J(2,s,rr),m3=J(3,s,rr),m4=J(4,s,rr),N=add(N0,scale(add(add(scale(m2,rr*rr,4n),scale(m3,-rr)),m4),1n,W*W)),cost=div(scale(m2,1n,2n*W*W),N),E=add(iv(-1n,2n),cost),U3=C(3n*E[1]*T,R),U4=C(4n*E[1]*T,R),f2=BigInt(x.floors[2].tick),f3=BigInt(x.floors[3].tick);rows.push({width:String(W),N:N.map(String),cost:cost.map(String),E:[String(F(E[0]*T,R)),String(C(E[1]*T,R))],U3:String(U3),U4:String(U4),gap3:String(f2-U3),gap4:String(f3-U4)})}out.push({R:x.R,rows})}return out}

if(typeof require!=="undefined"&&require.main===module){let floors=h4Charged(),trials=compactH4(floors);console.log(JSON.stringify({floors,trials}))}
