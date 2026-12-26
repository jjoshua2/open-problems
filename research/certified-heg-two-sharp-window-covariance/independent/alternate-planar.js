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

function independent2(sel,shapes,table,I) {const {D:scale,q:iq,pi:addPi,add:ia,sub:is,mul:im,div:id,sqrt:ir,ex:ie,isqrt:iz}=I;const from=x=>iq(x[0],x[1]),tick=10n**12n;let lens=[],sin=[];function upperTick(x){return (x[1]*tick+scale-1n)/scale}function lowerTick(x){return x[0]*tick/scale}
for(let i=0;i<=2048;i++){let t=iq(i,2048),step=id(is(iq(1),t),iq(16)),s=iq(0);for(let j=0;j<16;j++){let x=ia(t,im(step,iq(2*j+1,2))),rad=is(iq(1),im(x,x));rad=[rad[0]<0n?0n:rad[0],rad[1]];let v=ir(rad);s=ia(s,iq(upperTick(v),tick))}let l=upperTick(id(im(iq(4),im(s,step)),addPi)),ch=upperTick(is(iq(1),t));lens.push(i===0?tick:i===2048?0n:l<ch?l:ch);if(i&&lens[i]>lens[i-1])lens[i]=lens[i-1]}
for(let j=0;j<256;j++){let x=id(im(addPi,iq(j)),iq(512)),x2=im(x,x),t=x,s=iq(0);for(let n=0;n<12;n++){s=ia(s,t);t=id(im(t,x2),iq(-(2*n+2)*(2*n+3)*-1));t=[-t[1],-t[0]]} // lower alternating partial sum
let lo=s[0]<0n?0n:s[0];sin.push(lo*lo*tick/(scale*scale))}
if(lens.some((v,i)=>v!==BigInt(table.grid.lens[i])))throw Error("lens grid differs");if(sin.some((v,i)=>cmp(q(v,tick),P(table.grid.sinlo[i]))!==0n))throw Error("sin grid differs");
function upper(R,a,l,r){let m=cmp(a,l)<0n?S(l,a):cmp(a,r)>0n?S(a,r):q(0),den=pow(M(q(2),R),2),d0=D(pow(m,2),den),cross=D(M(q(4),M(a,l)),den),n=0n;for(let x of sin){let z=A(d0,M(cross,q(x,tick)));if(cmp(z,q(1))>=0n)continue;let i=iz(z[0]*2048n**2n/z[1]);n+=lens[Number(i)]}return M(pow(R,2),q(n,256n*tick))}
let rec=[];for(const {shape} of shapes){let H=Hpoly(shape.u),hf=H.map(from),cache=new Map;function gl(s){let k=str(s);if(cache.has(k))return cache.get(k);let x=from(s),y=im(x,x),t=x,er=iq(0);for(let i=0;i<40;i++){let u=id(t,iq(2*i+1));er=ia(er,u);t=id(im(t,y),iq(i+1));t=[-t[1],-t[0]]}let tail=id(t,iq(81));er=[er[0],er[1]+tail[1]];let erfc=is(iq(1),id(im(iq(2),er),ir(addPi))),hs=hf.reduceRight((z,v)=>ia(im(z,y),v),iq(0)),G=ia(erfc,im(im(x,hs),ie(y)));let g=q(G[0],scale);cache.set(k,g);return g}for(const z of table.ratios.filter(z=>z.shape===shape.name&&z.lam)){let R=P(z.R),a=M(R,P(z.aOverR)),lam=P(z.lam),l=S(a,M(q(2),R)),r=A(a,M(q(2),R)),stack=[[l,r,0]],cells=0,dep=0;while(stack.length){let [L,U,d]=stack.pop();cells++;dep=Math.max(dep,d);let g=gl(U);if(g[0]<=0n)throw Error("G lower");if(cmp(M(lam,g),M(U,upper(R,a,L,U)))>=0n)continue;if(d>=18||cells>12000)throw Error("radial");let m=M(q(1,2),A(L,U));stack.push([L,m,d+1],[m,U,d+1])}rec.push({shape:shape.name,R:z.R,aOverR:z.aOverR,cells,depth:dep,authorCells:z.cert.cells})}}return rec}
// Instantiate independent fixed-point library in a separate lexical scope.
const I=(()=>{const D=10n**60n;const fl=(n,d)=>{if(d<0n)return fl(-n,-d);return n>=0n?n/d:-((-n+d-1n)/d)},ce=(n,d)=>-fl(-n,d);const q=(n,d=1n)=>[fl(BigInt(n)*D,BigInt(d)),ce(BigInt(n)*D,BigInt(d))];const dec=s=>{s=String(s);let [a,b=""]=s.split(".");return q(BigInt(a+b),10n**BigInt(b.length))};const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));const mn=a=>a.reduce((x,y)=>x<y?x:y),mx=a=>a.reduce((x,y)=>x>y?x:y);const mul=(a,b)=>{let l=a.flatMap(x=>b.map(y=>x*y));return[fl(mn(l),D),ce(mx(l),D)]};const div=(a,b)=>{if(b[0]<=0n)throw Error("nonpositive denominator");let l=a.flatMap(x=>b.map(y=>fl(x*D,y))),h=a.flatMap(x=>b.map(y=>ce(x*D,y)));return[mn(l),mx(h)]};const isqrt=n=>{if(n<0n)throw Error("sqrt");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}};const sqrt=a=>[isqrt(a[0]*D),isqrt(a[1]*D)+1n];const sum=a=>a.reduce(add,q(0));function atan(k){let t=q(1,k),s=t;for(let n=1;n<=100;n++){t=div(t,q(k*k));let u=div(t,q(2*n+1));s=n%2?sub(s,u):add(s,u)}return [s[0]-div(t,q(k*k*203))[1],s[1]]}const pi=sub(mul(q(16),atan(5)),mul(q(4),atan(239)));function ex(x){if(x[0]<0n)throw Error("exp nonneg");let m=0;while(x[1]>D){x=div(x,q(2));m++}let t=q(1),s=t;for(let n=1;n<=70;n++){t=div(mul(t,x),q(n));s=n%2?sub(s,t):add(s,t)}let t41=div(mul(t,x),q(71));s=[s[0]-t41[1],s[1]];for(let i=0;i<m;i++)s=mul(s,s);return s}function boys(x){let t=q(1),s=t;for(let n=1;n<=160;n++){t=div(mul(t,mul(q(2),x)),q(2*n+1));s=add(s,t)}let r=div(mul(q(2),x),q(323));if(r[1]>=D)throw Error("boys tail");let tail=div(mul(t,r),sub(q(1),r));return mul([s[0],s[1]+tail[1]],ex(x))}
;return {D,q,pi,add,sub,mul,div,sqrt,ex,isqrt}})();
