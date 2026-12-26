const D=10n**90n;
function floor(n,d){if(d<=0n)throw Error('den');return n<0n?-((-n+d-1n)/d):n/d}const ceil=(n,d)=>-floor(-n,d);
function Q(n,d=1){n=BigInt(n);d=BigInt(d);return [floor(n*D,d),ceil(n*D,d)]}
const A=(x,y)=>[x[0]+y[0],x[1]+y[1]],N=x=>[-x[1],-x[0]],S=(x,y)=>A(x,N(y)),lo=x=>x.reduce((a,b)=>a<b?a:b),hi=x=>x.reduce((a,b)=>a>b?a:b),Z=Q(0),I=Q(1);
const M=(x,y)=>{let a=x.flatMap(u=>y.map(v=>u*v));return [floor(lo(a),D),ceil(hi(a),D)]};
const B=(x,y)=>{if(y[0]<=0n)throw Error('division');return [lo(x.flatMap(u=>y.map(v=>floor(u*D,v)))),hi(x.flatMap(u=>y.map(v=>ceil(u*D,v))))]};
function rt(n){if(n<0n)throw Error('negative');let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(b-a>1n){const m=(a+b)>>1n;if(m*m<=n)a=m;else b=m}return a}
const R=x=>[rt(x[0]*D),rt(x[1]*D)+1n],sum=a=>a.reduce(A,Z);
function atan(k){let s=Z,t=Q(1,k);for(let j=0;j<140;j++){const u=B(t,Q(2*j+1));s=A(s,j%2?N(u):u);t=B(t,Q(k*k))}return [s[0],s[1]+B(t,Q(281))[1]]}
const PI=S(M(Q(16),atan(5)),M(Q(4),atan(239)));
const cache=new Map();
function gaussian(x,boys){if(x[0]<0n)throw Error('x');const key=boys+':'+x.join(',');if(cache.has(key))return cache.get(key);
let t=I,s=I;let j=0;for(j=1;j<=440;j++){t=B(M(t,x),Q(j));const u=boys?B(t,Q(2*j+1)):t;s=A(s,j%2?N(u):u)}if(x[1]>=D*440n)throw Error('tail');t=B(M(t,x),Q(j));const u=boys?B(t,Q(2*j+1)):t;const r=[s[0]-u[1],s[1]];cache.set(key,r);return r}
function dec(x){let [a,b='']=String(x).split('.');return Q(BigInt(a+b),10n**BigInt(b.length))}
function cbrt(n){if(n<0n)throw Error('cube');let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/3)+1);while(b-a>1n){let m=(a+b)>>1n;if(m*m*m<=n)a=m;else b=m}return a}
function rat(s){return Q(...s.split('/').map(BigInt))}
function trig(x,odd){let t=odd?x:I,sum=t,z=M(x,x);for(let j=1;j<=160;j++){t=B(M(t,z),Q((2*j+(odd?0:-1))*(2*j+(odd?1:0))));sum=A(sum,j%2?N(t):t)}if(z[1]>10n**4n*D)throw Error('trig range');let j=161,next=B(M(t,z),Q((2*j+(odd?0:-1))*(2*j+(odd?1:0))));return[sum[0]-next[1],sum[1]]}
function weights(shape){const a3=B(M(Q(8),PI),Q(3)),a=[cbrt(a3[0]*D*D),cbrt(a3[1]*D*D)+1n],k=B(B(M(Q(4),PI),a),R(Q(2))),c=[];let b=shape.b.map(rat),J=shape.J;for(let h=1;h<=4;h++){let kh=M(Q(h),k),u=M(M(rat(shape.rho),Q(1,8)),kh),cu=trig(u,false),s=B(trig(B(u,Q(2)),true),B(u,Q(2)));let ts=[I,cu];for(let j=2;j<=J;j++)ts.push(S(M(M(Q(2),cu),ts[j-1]),ts[j-2]));let P=b[J];for(let j=1;j<=J;j++)P=A(P,M(M(Q(2),b[J+j]),ts[j]));let s2=M(s,s),s6=M(M(s2,s2),s2),f=M(s6,P),coef=B(M(Q(18),f),M(kh,kh));c.push({h,k:kh.map(String),k2:M(kh,kh).map(String),f:f.map(String),charge:coef.map(String),positive:coef[0]>0n})}return {pi:PI.map(String),a:a.map(String),k:k.map(String),modes:c}}

if(typeof require==="function")console.log(JSON.stringify(weights(JSON.parse(require("fs").readFileSync(process.argv[2]))),null,2));
