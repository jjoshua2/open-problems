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

function census(D=6){
let cos=[2,1,-1,-2,-1,1],sin=[0,1,1,0,-1,-1],m=[];for(let x=0;x<6;x++)for(let y=0;y<6;y++)m.push({x,y,e:-cos[x]-cos[y],v:[cos[x],sin[x],cos[y],sin[y]]});let occ=m.filter(v=>v.e<0),un=m.filter(v=>v.e>=0),base=occ.reduce((a,b)=>a.map((v,i)=>v+b.v[i]),[0,0,0,0]);if(occ.length!==13||occ.reduce((a,b)=>a+b.e,0)!==-28||base.join(",")!=="14,0,14,0")throw Error("shell");
function lists(a,holes){let z=Array.from({length:D+1},()=>Array.from({length:D+1},()=>[]));function rec(i,n,c,v){z[n][c].push(v);if(n===D)return;for(let j=i;j<a.length;j++){let k=holes?-a[j].e:a[j].e;if(c+k>D)continue;rec(j+1,n+1,c+k,v.map((x,i)=>x+a[j].v[i]))}}rec(0,0,0,[0,0,0,0]);return z}
let h=lists(occ,true),p=lists(un,false),hist=Array.from({length:D+1},()=>new Map());for(let n=0;n<=D;n++)for(let d=0;d<=D;d++)for(let e=0;e+d<=D;e++)for(let a of h[n][d])for(let b of p[n][e]){let v=base.map((x,i)=>x-a[i]+b[i]),w=8*13*13-v[0]**2-3*v[1]**2-v[2]**2-3*v[3]**2;if(w<0)throw Error("W");let z=hist[d+e];z.set(w,(z.get(w)||0)+1)}
let dp=Array.from({length:14},()=>new Map());dp[0].set(0,1n);for(let x of m)for(let n=13;n>=1;n--)for(let [e,c]of dp[n-1])dp[n].set(e+x.e,(dp[n].get(e+x.e)||0n)+c);let res=[...dp[13]].sort((a,b)=>a[0]-b[0]).map(([e,c])=>[e+28,c.toString()]);for(let d=0;d<=D;d++)if(BigInt([...hist[d].values()].reduce((a,b)=>a+b,0))!==BigInt(res.find(x=>x[0]===d)[1]))throw Error("census");
return {D,base,hist:hist.map(z=>[...z].sort((a,b)=>a[0]-b[0])),kinetic:res}}

function evaluate(h){
let scale=10n**40n,cc=(x,m)=>{if(!x)throw Error(m)},ceilScaled=x=>(x[0]*scale+x[1]-1n)/x[1],expNeg=x=>{cc(x[0]>=0n,"negative exponent");let y=x,s=0;while(cmp(y,q(1))>0n){y=D(y,q(2));s++;}let sum=q(1),term=q(1);for(let j=1;j<=26;j++){term=D(M(term,y),q(j));sum=A(sum,term)}let z=ceilScaled(D(q(1),sum));for(let j=0;j<s;j++)z=(z*z+scale-1n)/scale;return z};
function log1Upper(z){if(cmp(z,q(1))<=0n){let s=q(0);for(let j=1;j<=9;j++)s=A(s,M(q((-1n)**BigInt(j+1),j),pow(z,j)));return s}return z}
let cases=[["1/100","-25140064832128288757/900000001667934360"],["1/10","-12303239900250757844/449999997435612585"]];let temps=["0","1/100","1/50","3/100","1/25","1/20","11/200","3/50","13/200","7/100","3/40","2/25","9/100","91/1000","92/1000","93/1000","1/10","149/1000","3/20","151/1000","152/1000","1/5"];
let rows=[];for(let [vv,uu]of cases){let V=P(vv),U=P(uu),E=A(q(-28),M(V,q(20,3))),gap=S(E,U);cc(gap[0]>0n,"CI gap");for(let t of temps){let T=P(t),sumNew=0n,sumOld=0n;if(T[0]){for(let [d,ct]of h.kinetic){if(d===0)continue;let e=S(q(d),M(V,q(20,3)));cc(e[0]>0n,"tail");let n=BigInt(ct)*expNeg(D(e,T));sumOld+=n;if(d>h.D)sumNew+=n;else for(let [w,c]of h.hist[d]){let e=A(q(d),M(V,S(q(w,144),q(20,3))));cc(e[0]>0n,"diag gap");sumNew+=BigInt(c)*expNeg(D(e,T))}}}
cc(sumNew<=sumOld,"refinement");let n=q(sumNew,scale),o=q(sumOld,scale),L=S(E,M(T,log1Upper(n))),Lold=S(E,M(T,log1Upper(o))),delta=max(q(0),S(L,U)),deltaOld=max(q(0),S(Lold,U)),self=D(delta,M(q(26),V)),any=D(self,q(2));rows.push({V:vv,T:t,E:str(E),U:uu,tailNew:str(n),tailOld:str(o),Fdiag:str(L),oldFdiag:str(Lold),delta:str(delta),deltaOld:str(deltaOld),selfDistance:str(self),anyDiagonalDistance:str(any),strict:delta[0]>0n&&cmp(delta,deltaOld)>0n,rescue:delta[0]>0n&&deltaOld[0]===0n})}}
return rows}

// Replay: let h=census(); evaluate(h). Exact BigInt rational arithmetic.
