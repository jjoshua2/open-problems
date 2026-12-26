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

function alternate3(sel,frozen){const bases={extended:build(old,half),base:build(old,[])}, rec=[];function product(a,b){let m=a.length-1,n=b.length-1,o=Array.from({length:m+n+1},()=>q(0));for(let i=0;i<=m;i++)for(let j=0;j<=n;j++)o[i+j]=A(o[i+j],M(M(a[i],b[j]),q(comb(m,i)*comb(n,j),comb(m+n,i+j))));return o}function lp(L,R,n){let z=[q(1)];for(let i=0;i<n;i++)z=product(z,[L,R]);return product(z,Array.from({length:7-n},()=>q(1)))}function uniform(x){return Array.from({length:7},()=>x)}function coeff(z,i,L,R,h,a,rad,lam){let v=uniform(q(0));for(let j=-z.J;j<=z.J;j++)for(let k=0;k<=6;k++){let t=q(j+3-k);if(cmp(t,q(i))<=0n)continue;const c=M(z.b[j+z.J],q((k%2?-1n:1n)*comb(6,k),720));let w=lp(S(t,L),S(t,R),6);v=v.map((x,j)=>A(x,M(M(q(4),M(a,lam)),M(c,w[j]))))}const tl=abs(S(a,M(h,L))),tr=abs(S(a,M(h,R)));for(let [n,c]of [[2,M(q(1,2),pow(rad,3))],[3,M(q(-1,4),pow(rad,2))],[5,q(1,80)]]){let w=lp(tl,tr,n);v=v.map((x,i)=>A(x,M(c,w[i])))}const I=A(S(M(q(1,2),M(pow(rad,3),pow(M(q(2),rad),2))),M(q(1,4),M(pow(rad,2),pow(M(q(2),rad),3)))),D(pow(M(q(2),rad),5),q(80)));return v.map(x=>S(x,I))}
function subdiv(v){let a=[v[0]],b=[v.at(-1)],w=v;while(w.length>1){w=w.slice(1).map((x,i)=>M(q(1,2),A(x,w[i])));a.push(w[0]);b.push(w.at(-1))}return[a,b.reverse()]}
for(let row of frozen){if(!row.lam)continue;let z=bases[row.shape],R=P(row.R),a=M(R,P(row.aOverR)),h=D(P(row.scale),q(8)),lo=D(S(a,M(q(2),R)),h),mid=D(a,h),hi=D(A(a,M(q(2),R)),h),lam=P(row.lam),cc=[];for(let [l,r]of [[lo,mid],[mid,hi]])for(let i=0;cmp(q(i),r)<0n;i++){let L=max(l,q(i)),U=min(r,q(i+1));if(cmp(L,U)>=0n)continue;let stack=[[coeff(z,i,L,U,h,a,R,lam),0]],cells=0,depth=0;while(stack.length){let [v,d]=stack.pop();cells++;depth=Math.max(d,depth);if(v.every(x=>x[0]>=0n))continue;if(d>=20)throw Error("negative Bernstein");let [x,y]=subdiv(v);stack.push([x,d+1],[y,d+1])}cc.push({ok:true,cells,depth})}if(JSON.stringify(cc)!==JSON.stringify(row.cert))throw Error("different 3D cells");rec.push({shape:row.shape,scale:row.scale,R:row.R,aOverR:row.aOverR,cells:cc.reduce((s,x)=>s+x.cells,0)})}return rec}