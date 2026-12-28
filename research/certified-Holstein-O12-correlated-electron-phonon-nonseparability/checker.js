function verify(){
let k=Array(12).fill(-1),count=0,failed=0,mins=Array(6).fill(null),args=Array(6).fill(null),bins=Array(6).fill(0),exactChecks=0,decrements=0;
function numeric(x){let c=0,d=1;for(let j=0;j<12;j++){let diag=k[j]<0?-.75:-(2*k[j]+1)/8;d=diag-x-1/d*(j?1:0);if(Math.abs(d)<1e-12)d=-1e-12;if(d<0)c++}return c}
function propose(i){let l=-6,h=2;for(let b=0;b<20;b++){let m=(l+h)/2;if(numeric(m)>=i)h=m;else l=m}return Math.floor(l*1000)}
function exact(x){let p=1n,pp=0n,sg=1,n=0;for(let j=0;j<12;j++){let diag=k[j]<0?-750:-(2*k[j]+1)*125;let y=BigInt(diag-x)*p-1000000n*pp;if(y===0n)return null;let ns=y>0n?1:-1;if(sg!==ns)n++;sg=ns;pp=p;p=y}return n}
function eig(i){let x=propose(i);for(let tries=0;tries<10;tries++,x--){let n=exact(x);exactChecks++;if(n!==null&&n<i){decrements+=tries;return x}}throw Error('proposal failed')}
function rec(i,lo,hi,high,c){if(lo>32)return;if(i===12){if(hi<32)return;count++;bins[high]++;let x=eig(1),y=eig(2),L=128n*BigInt(x+y)+1000n*BigInt(c);// denominator128000
if(mins[high]===null||L<mins[high]){mins[high]=L;args[high]={k:k.slice(),x,y,c}}if(L < -680320n)failed++;return}k[i]=-1;rec(i+1,lo,hi+6,high,c);for(let j=6;j<16;j++){k[i]=j;rec(i+1,lo+j,hi+j+1,high+1,c+j*(j+1))}}
rec(0,0,0,0,0);return{count,bins,failed,exactChecks,decrements,mins:mins.map(String),args,target:"-680320/128000"}}

console.log(JSON.stringify(verify(),null,2));
