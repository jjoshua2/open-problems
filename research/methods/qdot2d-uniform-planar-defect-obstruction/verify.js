function check(reg,src){
const D=10n**15n,M=10000n,gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let d=gcd(a,b);return[a/d,b/d]}
const mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]),sub=(a,b)=>q(a[0]*b[1]-b[0]*a[1],a[1]*b[1]),add=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],fmt=a=>a.join("/");
const ceil=(a)=>{let n=a[0]*D;return n>=0n?(n+a[1]-1n)/a[1]:n/a[1]};
function root(a,k,up){if(a[0]<0n)throw Error('neg');let n=a[0]*D**BigInt(k),lo=0n,hi=1n;while(hi**BigInt(k)*a[1]<=n)hi*=2n;while(hi-lo>1n){let mid=(lo+hi)/2n;if(mid**BigInt(k)*a[1]<=n)lo=mid;else hi=mid}return q(up?hi:lo,D)}
function atan(x,n){let a=q(0),power=x,xx=mul(x,x);for(let j=0;j<n;j++){let t=div(power,q(2*j+1));a=j%2?sub(a,t):add(a,t);power=mul(power,xx)}return a}
let pilo=sub(mul(q(16),atan(q(1,5),20)),mul(q(4),atan(q(1,239),21))),pihi=sub(mul(q(16),atan(q(1,5),21)),mul(q(4),atan(q(1,239),20)));
function decimal(s){let [a,b='']=s.split('.');return q(BigInt(a+b),10n**BigInt(b.length))}
function shell(n){let s=0,j=1;while(n){let k=Math.min(j,n);s+=j*k;n-=k;j++}return s}
let r1=[],r2=[];for(let i=0n;i<M;i++){r1.push(root(q(M-i,M),2,true));r2.push(root(q(i+1n,M),3,true))}
let rows=[];for(let l of reg.split('\n')){let [id,old]=l.split(',');if(!id.startsWith('QDot2D/')||l.split(',')[6]!=='QD-OBLATE')continue;let [N,u,d,wS]=id.match(/harmonic_(\d+)_O_(\d+)_(\d+)_w([\d.]+)/).slice(1);N=BigInt(N);u=Number(u);d=Number(d);let s=src.find(x=>x.id===id);if(!s?.match||s.model!=='QDot2D'||s.lattice!=='harmonic'||s.boundary!=='O'||BigInt(s.sites)!==N||s.params.N_up!==u||s.params.N_dn!==d)throw Error('source');let w=decimal(wS),wmeta=decimal(s.omegaToken);if(cmp(wmeta,w)>0n)w=wmeta; w=add(w,q(1,1000000000));
let a=mul(q(9n*N*N,20n),pihi),b=mul(q(2),root(q(81n*N*N*N,175n),2,false)),ab=sub(a,b);if(ab[0]<=0n)throw Error('coefficient');let F=mul(q(shell(u)+shell(d)-1),w),C=mul(ab,root(div(mul(q(4),mul(w,w)),mul(q(3n*N),pilo)),3,true));
let mx=0n,at;for(let i=0;i<Number(M);i++){let val=ceil(add(w,add(mul(F,r1[i]),mul(C,r2[i]))));if(val>mx){mx=val;at=i}}
let oldQ=q(...old.split('/'));rows.push({id,old,omegaUpper:fmt(w),meshUpper:fmt(q(mx,D)),cell:at,strictDominated:cmp(q(mx,D),oldQ)<0n});
}return {rows,counts:{total:rows.length,dominated:rows.filter(x=>x.strictDominated).length},pi:{lo:fmt(pilo),hi:fmt(pihi)},mesh:String(M),rootScale:String(D)}}
