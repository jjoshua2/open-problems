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

function cert(){
const cc=(x,m)=>{if(!x)throw Error(m)},expCap=x=>A(x,D(pow(x,2),M(q(2),S(q(1),D(x,q(3)))))),factorial=n=>{let z=1n;for(let i=2;i<=n;i++)z*=BigInt(i);return z},returnCount=n=>{let z=0n;for(let a=0;a<=n;a++)for(let b=0;b<=n-a;b++){let c=n-a-b;z+=factorial(2*n)/(factorial(a)**2n*factorial(b)**2n*factorial(c)**2n)}return z},coeff=Array.from({length:7},(_,n)=>q(returnCount(n),6n**BigInt(2*n)));
function calc(k0,T0,Q0,h){let k=P(k0),T=P(T0),Q=P(Q0),x=D(M(q(2),k),T),a=expCap(x),b=D(a,A(q(1),a)),p=D(M(q(6),A(q(1),k)),T),K=pow(A(q(1),a),3),W=A(q(1),M(b,Q)),R=M(K,pow(W,4)),r=M(p,R);if(cmp(r,q(1))>=0n)return {k:k0,T:T0,Q:Q0,M:h,pass:false,r:str(r),reason:"walk radius"};let z=pow(r,2),ss;if(h){ss=A(sum(coeff.slice(0,h+1).map((c,n)=>M(c,pow(z,n)))),D(M(coeff[h],pow(z,h+1)),S(q(1),z)))}else ss=A(q(1),D(z,M(q(6),S(q(1),z))));let F=M0(W,R,ss),C=D(M(pow(W,2),R),S(q(1),r)),row=A(q(1),M(C,S(pow(D(A(q(1),r),S(q(1),r)),3),q(1)))),pass=cmp(F,Q)<=0n;return {k:k0,T:T0,Q:Q0,M:h,a:str(a),b:str(b),p:str(p),K:str(K),W:str(W),R:str(R),r:str(r),F:str(F),margin:str(S(Q,F)),C:str(C),row:str(row),pass};}
function M0(...xs){return xs.reduce(M,q(1))}
let cases=[["1/40","36/5","3",0],["1/20","8","5/2",0],["1/40","34/5","9/5",6],["1/20","37/5","183/100",6],["0","7","2",6]],controls=[["1/40","71/10","3",0],["1/20","79/10","5/2",0],["1/40","67/10","9/5",6],["1/20","73/10","183/100",6]];

let accepted=cases.map(c=>calc(...c)),negative=controls.map(c=>calc(...c)),rounds=[["22","19/20"],["17","93/100"],["44","39/40"],["53","49/50"],["7","6/7"]];let bounds=accepted.map((r,i)=>{let [c,t]=rounds[i].map(P);cc(r.pass&&cmp(P(r.C),c)<=0n&&cmp(P(r.r),t)<=0n,"round");return {C:str(c),r:str(t),row:str(A(q(1),M(c,S(pow(D(A(q(1),t),S(q(1),t)),3),q(1)))))}});
let prior=cases.slice(0,4).map(([k,T])=>{let x=D(M(q(2),P(k)),P(T)),p=D(M(q(6),A(q(1),P(k))),P(T)),K=pow(A(q(1),x),3),a=M(M(M(q(6),K),x),p),b=S(q(1),M(K,A(p,M(q(6),x)))),c=K,disc=S(pow(b,2),M(q(4),M(a,c)));cc(a[0]>0n&&disc[0]<0n,"old obstruction");return {k,T,a:str(a),b:str(b),c:str(c),disc:str(disc)}});
return {counts:coeff.map(str),raw:coeff.map((v,i)=>returnCount(i).toString()),cases:accepted,controls:negative,bounds,prior};}

// Exact hosted BigInt: call cert().
