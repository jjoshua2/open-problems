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
function coeff(s){return Q(...s.split('/').map(BigInt))}function choose(n,k){let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x}function fact(n){let x=1n;for(let k=2;k<=n;k++)x*=BigInt(k);return x}
function weights(shapes){let a2=B(M(Q(2),PI),R(Q(3))),a=R(a2),kap2=M(Q(4),a2),out=[];for(let {shape}of shapes){let modes=[];for(let h=1;h<=4;h++){let y=M(Q(h*h),a2),x=M(Q(h),a),H=Z;for(let[j,u]of shape.u.entries()){let n=2*j+1,lag=Z,t=I;for(let k=0;k<=n;k++){lag=A(lag,M(t,Q(choose(n,k),fact(k))));t=M(t,M(Q(-2),y))}H=A(H,M(coeff(u),lag))}let erf=M(M(Q(2),B(x,R(PI))),gaussian(y,true)),w=A(B(S(I,erf),x),M(gaussian(y,false),H));modes.push({h,k2:M(Q(h*h),kap2).map(String),w:w.map(String),positive:w[0]>0n})}out.push({name:shape.name,modes})}return{pi:PI.map(String),a:a.map(String),weights:out}}

if(typeof require==="function")console.log(JSON.stringify(weights(JSON.parse(require("fs").readFileSync(process.argv[2]))),null,2));
