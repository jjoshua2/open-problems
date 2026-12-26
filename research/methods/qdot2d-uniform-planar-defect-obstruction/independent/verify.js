function verify(src,reg){
const D=10n**18n,M=10000n,abs=x=>x<0n?-x:x,gcd=(a,b)=>b?gcd(b,a%b):abs(a),q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);return[a/g,b/g]},add=(a,b)=>q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-a[1]*b[0],ceil=(a,b)=>(a+b-1n)/b,must=(a,s)=>{if(!a)throw Error(s)},parse=s=>{let [a,b='']=s.split('.');return q(a+b,10n**BigInt(b.length))},fmt=a=>a.join('/');
function atanInv(k,n){let t=q(0);for(let i=0;i<n;i++)t=add(t,q(i%2?-1n:1n,BigInt(2*i+1)*BigInt(k)**BigInt(2*i+1)));return t}
let lo=q(314159265358979323846n,10n**20n),hi=q(314159265358979323847n,10n**20n);must(cmp(lo,mul(q(4),add(atanInv(2,60),atanInv(3,60))))<0n&&cmp(hi,mul(q(4),add(atanInv(2,61),atanInv(3,61))))>0n,'independent pi');
function rf(a,k){let val=a[0]*D**BigInt(k),l=0n,h=1n;while(h**BigInt(k)*a[1]<=val)h*=2n;while(h-l>1n){let v=(h+l)/2n;if(v**BigInt(k)*a[1]<=val)l=v;else h=v}must(l**BigInt(k)*a[1]<=val&&h**BigInt(k)*a[1]>val,'directed root');return l}
function ru(a,k){let r=rf(a,k);return r+1n;}
const r1=[],r2=[];for(let i=0n;i<M;i++){r1.push(ru(q(M-i,M),2));r2.push(ru(q(i+1n,M),3));}
let integ=j=>[[3,2],[-9,3],[3,5]].reduce((t,[a,k])=>add(t,q(BigInt(a)*2n**BigInt(k+j+1),BigInt((k===2?1:k===3?4:16)*(k+j+1)))),q(0));must(cmp(integ(0),q(1))===0n&&cmp(integ(1),q(36,35))===0n&&cmp(integ(-1),q(6,5))===0n,'radial integral');
let out=[];for(let line of reg){let [id,old]=line.split(','),s=src.find(x=>x.id===id);must(s&&s.params.N_up+s.params.N_dn===s.sites,'species');let b=parse(id.split('_w')[1]),w=parse(s.omegaToken);w=add(cmp(b,w)>0n?b:w,q(1,1000000000));let N=BigInt(s.sites),shell=0;for(let k of [s.params.N_up,s.params.N_dn]){let j=0,levels=[];while(levels.length<k){j++;for(let x=0;x<j;x++)levels.push(j);}for(let x of levels.slice(0,k))shell+=x;}
let A=sub(mul(q(9n*N*N,20n),hi),q(2n*rf(q(81n*N**3n,175n),2),D));must(cmp(A,q(0))>0n,'A positive');let C=mul(A,q(ru(div(mul(q(4),mul(w,w)),mul(q(3n*N),lo)),3),D));let W=ceil(w[0]*D,w[1]),B=BigInt(shell-1)*W,CC=ceil(C[0]*D,C[1]),max=0n,cell=-1;
for(let i=0;i<10000;i++){let upper=W+ceil(B*r1[i]+CC*r2[i],D);if(upper>max){max=upper;cell=i}}
let L=q(...old.split('/'));must(cmp(q(max,D),L)<0n,'nonwin');out.push({id,old,omegaUpper:fmt(w),upper:fmt(q(max,D)),cell,margin:fmt(sub(L,q(max,D)))});}
return {pi:[fmt(lo),fmt(hi)],radial:[fmt(integ(0)),fmt(integ(1)),fmt(integ(-1))],rows:out};
}