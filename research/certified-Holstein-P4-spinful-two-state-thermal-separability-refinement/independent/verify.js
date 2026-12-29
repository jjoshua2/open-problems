function audit(author){
const S=10n**60n,T=10000n;function f(a,b){if(b<=0n)throw Error('den');return a>=0n?a/b:-((-a+b-1n)/b)}function c(a,b){return -f(-a,b)}const q=(a,b=1n)=>[f(a*S,b),c(a*S,b)],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));function mul(a,b){let v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((a,b)=>a<b?-1:a>b?1:0);return[f(v[0],S),c(v[3],S)]}function div(a,b){if(b[0]<=0n)throw Error('div');return mul(a,[f(S*S,b[1]),c(S*S,b[0])])}function irt(x){let z=1n;while(z*z<=x)z*=2n;let l=0n;while(z-l>1n){let m=(z+l)/2n;if(m*m<=x)l=m;else z=m}return l}const sqrt=a=>[irt(a[0]*S),irt(a[1]*S)+1n];
function expNeg(x){let u=div(x,q(8n)),term=q(1n),sum=term,upper,lower;for(let i=1;i<=81;i++){term=div(mul(term,u),q(BigInt(i)));sum= i%2?sub(sum,term):add(sum,term);if(i===80)upper=sum[1];if(i===81)lower=sum[0]}let ans=[lower,upper];for(let i=0;i<3;i++)ans=mul(ans,ans);return ans}
function logUnit(a){let z=div(sub(a,q(1n)),add(a,q(1n))),z2=mul(z,z),term=z,sum=q(0n);for(let j=0;j<100;j++){sum=add(sum,div(term,q(BigInt(2*j+1))));term=mul(term,z2)}let tail=div(term,mul(q(201n),sub(q(1n),z2)));return [2n*sum[0],2n*(sum[1]+tail[1])]}
const ln2=logUnit(q(2n));
function log(a){if(a[0]<=0n)throw Error('log domain');function one(x){let k=0n,b=[x,x];while(b[0]<S){b=mul(b,q(2n));k--}while(b[0]>=2n*S){b=div(b,q(2n));k++}return add(logUnit(b),mul(q(k),ln2))}return [one(a[0])[0],one(a[1])[1]]}

const delta=q(90160841601n,10n**12n),gap=q(528690798310n,10n**12n),C=q(-9763297828555n,10n**12n),scale=10n**20n,grid=[1n,2n,3n,4n,6n,8n,12n,16n];
function contain(a,b){if(a[0]<BigInt(b[0])*scale||a[1]>BigInt(b[1])*scale)throw Error('containment')}
let rows=[],checks=0;
for(let i=0;i<8;i++){let s=q(grid[i],4n),beta=div(s,q(4n)),B=add(mul(beta,add(C,q(12n))),sub(log(q(36n)),mul(q(3n),log(sub(q(1n),expNeg(s))))));contain(B,author.arr[i].B);checks++;if(B[0]<=ln2[1])throw Error('derivative');
const a=author.arr[i],history=[];
function at(t){let T=q(t,10000n),ex=expNeg(div(delta,T)),bonus=mul(T,log(add(q(1n),ex))),margin=add(sub(gap,mul(T,B)),bonus);if(mul(T,beta)[1]>=S)throw Error('beta');return {t,ex,bonus,margin}}
for(const row of [...a.history,author.nexts[i]]){let r=at(BigInt(row.t));for(const k of ['ex','bonus','margin']){contain(r[k],row[k]);checks++}if(r.margin[0]<=0n&&r.margin[1]>=0n)throw Error('ambig');history.push(r)}
if(a.lo===null){if(at(1028n).margin[1]>=0n)throw Error('baseline')}else{if(at(BigInt(a.lo)).margin[0]<=0n||at(BigInt(a.hi)).margin[1]>=0n||BigInt(a.hi)!==BigInt(a.lo)+1n)throw Error('grid')}
if(at(2000n).margin[1]>=0n||at(1109n).margin[1]>=0n)throw Error('next');
rows.push({g:grid[i],B,history,lo:a.lo,hi:a.hi})}
const win=rows[5],r=win.history.find(x=>x.t===1108n);if(r.margin[0]<=0n||win.lo!=='1108'||win.hi!=='1109')throw Error('winner');if(author.arr.filter(x=>x.lo!==null).map(x=>x.lo).join(',')!=='1097,1108,1044')throw Error('other gains');
const gain=80n,relative=div(q(gain),q(1028n));contain(relative,author.relativeGain);checks++;if(gain<50n||relative[0]<q(5n,100n)[0])throw Error('material');
return JSON.parse(JSON.stringify({S,checks,rows,win:r,relative},(_,x)=>typeof x==='bigint'?x.toString():x));}
if(typeof module!=='undefined'){const fs=require('fs');console.log(JSON.stringify(audit(JSON.parse(fs.readFileSync(process.argv[2],'utf8'))),null,2));}
