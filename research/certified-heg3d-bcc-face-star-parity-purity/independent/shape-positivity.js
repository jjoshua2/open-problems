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
function hor(H,y){return H.slice().reverse().reduce((r,c)=>A(M(r,y),c),q(0));}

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

const sh=build(["-.989611","-.901544","-.749742","-.6","-.209",".083141",".615353","1.128063","1.848246","2.216781"],[]),rho=q(40796703,25000000),C=A(D(sh.g0,rho),M(q(3,4),M(pow(rho,2),sh.m2)));ck(cmp(C,q(898334428208,1000000000000))<0,"C");console.log(JSON.stringify({C:str(C),b:sh.b.map(str),J:sh.J,rho:str(rho)},null,2));


function divroot(p,r){let b=Array(p.length-1).fill(null).map(()=>q(0));b[b.length-1]=p.at(-1);for(let j=b.length-2;j>=0;j--)b[j]=A(p[j+1],M(r,b[j+1]));ck(S(p[0],N(M(r,b[0])))[0]===0n,"root");return b} // p0=-r*b0
function addp(p,t){let d=Math.max(p.length,t.length);return Array.from({length:d},(_,i)=>A(p[i]||q(0),t[i]||q(0)))}
function checkPos(p,l,r){let stack=[[l,r,0]],cells=0,depth=0;while(stack.length){let [a,b,d]=stack.pop();cells++;depth=Math.max(depth,d);if(bern(p,a,b).every(x=>x[0]>=0n))continue;if(d>=16)throw Error("not positive");let m=M(q(1,2),A(a,b));ck(hor(p,m)[0]>=0n,"negative");stack.push([a,m,d+1],[m,b,d+1])}return{cells,depth}}
let Cheb=[[q(1)],[q(0),q(1)]],Ppoly=[sh.b[sh.J]];for(let j=1;j<=sh.J;j++){if(j>=2)Cheb[j]=addp([q(0),...Cheb[j-1].map(v=>M(q(2),v))],Cheb[j-2].map(N));Ppoly=addp(Ppoly,Cheb[j].map(v=>M(M(q(2),sh.b[sh.J+j]),v)))}
for(let r of ["-.989611","-.901544","-.749742","-.6","-.209",".083141",".615353"].map(P))Ppoly=divroot(divroot(Ppoly,r),r);
let fourier=checkPos(Ppoly,q(-1),q(1)),real={cells:0,depth:0,pieces:sh.pieces.length};for(let j=0;j<sh.pieces.length;j++){let p=sh.pieces[j].slice();for(let c of sh.contacts)if(cmp(c,q(j))>=0n&&cmp(c,q(j+1))<=0n)p=divroot(divroot(p,c),c);let z=checkPos(p,q(j),q(j+1));real.cells+=z.cells;real.depth=Math.max(real.depth,z.depth)}console.log(JSON.stringify({fourier,real,C:str(C)}))
