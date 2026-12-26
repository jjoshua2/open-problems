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


function alternative(h,rows){
let scale=10n**45n,ceil=x=>(x[0]*scale+x[1]-1n)/x[1];
function exp(x){let s=0;while(cmp(x,q(1,2))>0n){x=D(x,q(2));s++}let v=q(1),t=q(1);for(let j=1;j<=24;j++){t=D(M(t,N(x)),q(j));v=A(v,t)}let z=ceil(v);for(let j=0;j<s;j++)z=(z*z+scale-1n)/scale;return z}
function logU(x){if(cmp(x,q(1))>0n)return x;let w=D(x,A(q(2),x)),v=q(0);for(let j=0;j<12;j++)v=A(v,D(pow(w,2*j+1),q(2*j+1)));let rest=D(pow(w,25),M(q(25),S(q(1),pow(w,2))));return M(q(2),A(v,rest))}
let out=[];for(let row of rows){let V=P(row.V),T=P(row.T),U=P(row.U),E=A(q(-28),M(V,q(20,3))),n=0n,o=0n;if(T[0])for(let[d,c]of h.kinetic){if(!d)continue;let x=BigInt(c)*exp(D(S(q(d),M(V,q(20,3))),T));o+=x;if(d>6)n+=x;else for(let[w,c]of h.hist[d])n+=BigInt(c)*exp(D(A(q(d),M(V,S(q(w,144),q(20,3)))),T))}let f=S(E,M(T,logU(q(n,scale)))),g=S(E,M(T,logU(q(o,scale))));let a=max(q(0),S(f,U)),b=max(q(0),S(g,U));if(cmp(a,P(row.delta))<0n||cmp(b,P(row.deltaOld))<0n)throw Error('alt weaker '+row.V+' '+row.T);out.push({V:row.V,T:row.T,delta: str(low(a)),old: str(low(b)),authorDelta:row.delta});}return out}