const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t;}return a<0n?-a:a;};
function q(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error('zero');if(b<0n){a=-a;b=-b;}let g=gcd(a,b);return[a/g,b/g];}
const P=s=>{let z=String(s);if(z.includes('/'))return q(...z.split('/'));let[a,b='']=z.split('.');return q(a+b,10n**BigInt(b.length));},A=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>q(a[0]*b[0],a[1]*b[1]),N=a=>q(-a[0],a[1]),S=(a,b)=>A(a,N(b)),D=(a,b)=>q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>q(a[0]**BigInt(n),a[1]**BigInt(n)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.join('/'),abs=a=>a[0]<0n?N(a):a,min=(a,b)=>cmp(a,b)<=0n?a:b,max=(a,b)=>cmp(a,b)>=0n?a:b,sum=a=>a.reduce(A,q(0));
function ck(c,m){if(!c)throw Error(m);}
const comb=(n,k)=>{let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n+1-j)/BigInt(j);return x;},fac=[1n];for(let j=1;j<=64;j++)fac.push(fac[j-1]*BigInt(j));
function atan(d,n){let t=sum(Array.from({length:n},(_,j)=>q(j%2?-1:1,BigInt(2*j+1)*BigInt(d)**BigInt(2*j+1))));let s=A(t,q(n%2?-1:1,BigInt(2*n+1)*BigInt(d)**BigInt(2*n+1)));return[min(t,s),max(t,s)];}
const a=atan(5,32),b=atan(239,16),pi=[S(M(q(16),a[0]),M(q(4),b[1])),S(M(q(16),a[1]),M(q(4),b[0]))];
function sqrtI(x){let scale=10n**35n,lo=0n,hi=scale;while(hi*hi*x[1]<=x[0]*scale*scale)hi*=2n;while(hi-lo>1n){let m=(lo+hi)/2n;if(m*m*x[1]<=x[0]*scale*scale)lo=m;else hi=m;}return[q(lo,scale),q(hi,scale)];}
const ci=[D(q(1),sqrtI(pi[1])[1]),D(q(1),sqrtI(pi[0])[0])];
function low(x,scale=10n**18n){let n=x[0]*scale/x[1];if(x[0]<0n&&x[0]*scale%x[1])n--;return q(n,scale);}
function Hpoly(u){let H=Array(2*u.length).fill(null).map(()=>q(0));for(let j=0;j<u.length;j++){let n=2*j+1;for(let k=0;k<=n;k++)H[k]=A(H[k],M(P(u[j]),q((-2n)**BigInt(k)*comb(n,k),fac[k])));}return H;}
function hor(H,y){return H.slice().reverse().reduce((r,c)=>A(M(r,y),c),q(0));}
function Glo(H,s){
 let y=pow(s,2),hs=hor(H,y),n=40,term=s,er=q(0),ex=q(1),v=q(1);
 for(let j=0;j<n;j++){er=A(er,D(term,q(2*j+1)));term=D(M(N(term),y),q(j+1));
   if(j>0){v=D(M(v,y),q(j));ex=A(ex,v);}
 }
 ck(cmp(term,q(0))>=0n&&cmp(er,q(0))>=0n&&cmp(y,q(n+1))<0n,'Taylor tail');
 let erHi=A(er,D(term,q(2*n+1))),erfc=S(q(1),M(M(q(2),ci[1]),erHi)),next=D(M(v,y),q(n)),expLo=D(q(1),A(ex,D(next,S(q(1),D(y,q(n+1)))))),expHi=D(q(1),ex);
 return A(erfc,M(M(s,hs),cmp(hs,q(0))>=0n?expLo:expHi));
}
function certMonotone(H,maxS,firstRootLo){
 let y=pow(maxS,2),d=H.length;
 let R=H.map((h,j)=>S(M(q(2*j+1,2),h),j?H[j-1]:q(0)));R.push(N(H.at(-1)));R[0]=S(R[0],ci[0]);
 // Exact Bernstein over whole interval, split adaptive if necessary; independent from prior Sturm.
 let cells=0,stack=[[q(0),y]],margin=null;
 while(stack.length){let [l,r]=stack.pop();cells++;
  let c=Array.from({length:d+1},(_,j)=>M(pow(S(r,l),j),sum(Array.from({length:d-j+1},(_,h)=>M(M(R[j+h],q(comb(j+h,j))),pow(l,h))))));
  let B=Array.from({length:d+1},(_,k)=>sum(Array.from({length:k+1},(_,j)=>M(c[j],q(comb(k,j),comb(d,j))))));
  let upper=B.reduce(max,q(-1000000));
  if(cmp(upper,q(0))<0n){margin=margin===null?upper:max(margin,upper);continue;}
  ck(cells<4096,'monotone proof budget');let m=D(A(l,r),q(2));stack.push([l,m],[m,r]);
 }
 ck(cmp(y,P(firstRootLo))<0n,'prior Sturm first root crosscheck');
 return {cells,upper:str(margin)};
}

const old=["-.987","-.902","-.753","-.582","-.191",".101",".62394","1.1422","1.871","2.245"],local2=["-.989879","-.906603","-.751100","-.602524","-.225999",".085618",".609645","1.133376","1.838980","2.219489"],half=["-1.078496",".509093","-.309343"];
function pm(a,b){let o=Array(a.length+b.length-1).fill(null).map(()=>q(0));for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)o[i+j]=A(o[i+j],M(a[i],b[j]));return o}
function polyPow(a,n){let o=[q(1)];for(let i=0;i<n;i++)o=pm(o,a);return o}
function build(params,free){let J=20+free.length,roots=params.slice(0,7).map(P),contacts=params.slice(7).map(x=>M(P(x),q(8))),B=[q(1)];for(let a of roots)B=pm(B,[M(a,a),M(q(-2),a),q(1)]);let cols=Array.from({length:7+free.length},(_,j)=>pm(B,polyPow([q(1),q(-1)],j)));function laur(p){let b=Array(2*J+1).fill(null).map(()=>q(0));for(let k=0;k<p.length;k++)for(let l=0;l<=k;l++)b[J+k-2*l]=A(b[J+k-2*l],M(p[k],q(comb(k,l),2n**BigInt(k))));return b}function hv(b,s,order=0){let o=q(0);for(let j=-J;j<=J;j++)for(let k=0;k<=6;k++){let d=S(q(j+3-k),s);if(d[0]>0n)o=A(o,M(M(b[j+J],q((k%2?-1n:1n)*comb(6,k))),pow(d,6-order)))}return M(o,order===0?q(1,720):q(-1,120))}
let lc=cols.map(laur),mat=[cols.map(p=>hor(p,q(1))),...contacts.flatMap(s=>[lc.map(b=>hv(b,s)),lc.map(b=>hv(b,s,1))])],rhs=mat.map((row,i)=>S(q(i===0?1:0),sum(free.map((x,j)=>M(P(x),row[7+j]))))),m=mat.map((row,i)=>[...row.slice(0,7),rhs[i]]);
for(let j=0;j<7;j++){let i=m.findIndex((r,i)=>i>=j&&r[j][0]);if(i<0)throw Error("singular");[m[j],m[i]]=[m[i],m[j]];let k=m[j][j];m[j]=m[j].map(x=>D(x,k));for(let i=0;i<7;i++)if(i!==j){let t=m[i][j];m[i]=m[i].map((x,k)=>S(x,M(t,m[j][k])))}}let qq=[...m.map(r=>r[7]),...free.map(P)],poly=Array.from({length:J+1},(_,i)=>sum(cols.map((c,j)=>M(c[i]||q(0),qq[j])))),b=laur(poly);
if(cmp(sum(b),q(1))||cmp(hv(b,q(0)),q(1,2))||contacts.some(s=>hv(b,s)[0]||hv(b,s,1)[0]))throw Error("normalization/contact");
function piece(n){let v=Array(7).fill(null).map(()=>q(0));for(let j=-J;j<=J;j++)for(let k=0;k<=6;k++){let t=j+3-k;if(t<=n)continue;for(let i=0;i<=6;i++)v[i]=A(v[i],M(b[j+J],q(((-1n)**BigInt(k+i))*comb(6,k)*comb(6,i)*BigInt(t)**BigInt(6-i),720)))}return v}
let pieces=Array.from({length:J+3},(_,n)=>piece(n));let g0=M(q(1,15),A(A(M(q(66),b[J]),M(q(52),b[J+1])),M(q(2),b[J+2]))),m2=M(q(1,64),A(q(1,2),M(q(2),sum(Array.from({length:J},(_,j)=>M(q((j+1)**2),b[J+j+1]))))));
function H(s){let n=Number(s[0]/s[1]);if(n>=pieces.length)return q(0);return hor(pieces[n],s)}
return {J,b,contacts,g0,m2,pieces,H,hv};}
function bern(p,l,r){let d=p.length-1;let c=Array.from({length:d+1},(_,j)=>M(pow(S(r,l),j),sum(Array.from({length:d-j+1},(_,h)=>M(M(p[j+h],q(comb(j+h,j))),pow(l,h))))));return Array.from({length:d+1},(_,k)=>sum(Array.from({length:k+1},(_,j)=>M(c[j],q(comb(k,j),comb(d,j))))))}
function proveH2(shape){let stack=[],bad=[],cells=0;for(let n=0;n<shape.pieces.length;n++){let r=min(q(n+1),shape.contacts[0]);if(cmp(r,q(n))>0n)stack.push([q(n),r,shape.pieces[n].slice(2).map((v,i)=>M(q((i+2)*(i+1)),v)),0])}while(stack.length){let[l,r,p,depth]=stack.pop();cells++;let B=bern(p,l,r);if(B.every(v=>v[0]>=0n))continue;let m=M(q(1,2),A(l,r));if(hor(p,m)[0]<0n||depth>=16){bad.push({l:str(l),r:str(r),at:str(m),v:str(hor(p,m)),depth});continue}stack.push([l,m,p,depth+1],[m,r,p,depth+1])}return {cells,bad}}

function screen(s,hshape){let S3={extended:build(old,half),base:build(old,[])},H2=hshape.map(x=>({name:x.shape.name,H:Hpoly(x.shape.u),C:x.shape.C})),tn=x=>Number(x[0]*10n**20n/x[1])/1e20, out=[];
function numG(H,s){let y=s*s,term=s,er=0;for(let j=0;j<40;j++){er+=term/(2*j+1);term*=-y/(j+1)}let h=H.map(tn).reverse().reduce((v,c)=>v*y+c,0);return 1-2/Math.sqrt(Math.PI)*er+s*Math.exp(-y)*h}
for(let x of s.cases){let c=tn(P(x.c)),cur=x.dim===3?S3[x.shape]:null,rho=x.dim===3?tn(P(x.scale)):null,C=x.dim===3?tn(A(D(cur.g0,P(x.scale)),M(q(3,4),M(pow(P(x.scale),2),cur.m2)))):null;
for(let rr of s.R)for(let ratio of s.aOverR){let R=tn(P(rr)),a=R*tn(P(ratio)),lo=a-2*R,hi=a+2*R,mu=R**x.dim,best=null;let opts=x.dim===2?H2:[{name:x.shape,C}];for(let o of opts){if(x.dim===2&&hi>1.905||x.dim===3&&hi>tn(cur.contacts[0])*rho/8)continue;let L=0,at=0,noAngle=0;
for(let i=1;i<800;i++){let d=lo+(hi-lo)*i/800,wd=x.dim===2?numG(o.H,d)/d:2*cur.pieces[Math.floor(8*d/rho)].map(tn).reverse().reduce((v,c)=>v*(8*d/rho)+c,0)/d;if(!(wd>0))continue;let W=0;
if(x.dim===3){let F=t=>R**3*t*t/2-R*R*t**3/4+t**5/80;W=(F(2*R)-F(Math.abs(a-d)))/(2*a*d)}
else{for(let j=0;j<256;j++){let t=Math.sqrt((a-d)**2+4*a*d*Math.sin(Math.PI*(j+.5)/512)**2)/(2*R);if(t<1)W+=2*R*R/Math.PI*(Math.acos(t)-t*Math.sqrt(1-t*t))/256}}
if(W/wd>L){L=W/wd;at=d}
let t=Math.abs(a-d)/(2*R),W0=x.dim===2?2*R*R/Math.PI*(Math.acos(t)-t*Math.sqrt(1-t*t)):(4*R+2*R*t)*(2*R-2*R*t)**2/16;
noAngle=Math.max(noAngle,W0/wd)
}
let B=2*((x.dim===3?C:tn(P(o.C)))-c),f=L*B;if(!best||f<best.f)best={shape:o.name,L,at,f,noAngle:noAngle*B}}
out.push({id:x.id,dim:x.dim,R:rr,aOverR:ratio,mu,best,ratio:best?best.f/(mu*mu):null})
}}
return out}