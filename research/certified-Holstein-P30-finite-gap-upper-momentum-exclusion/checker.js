
function compute(raw){
const assert=(x,m)=>{if(!x)throw Error(m)}, N=30,M=6000,shift=5n,B=(1n<<150n)-1n,last=145n;
assert(raw.length===M&&raw.every(q=>typeof q==="string"&&/^[1-9][0-9]*$/.test(q)),"chunk");
const q=raw.map(BigInt),L=x=>(x>>shift)|((x&31n)<<last),R=x=>((x<<shift)&B)|(x>>last);
let all=[0n],map=new Map([[0n,0]]),cursor=0;
while(all.length<M){let x=all[cursor++],a=[L(x),R(x),x+1n];if(x&31n)a.push(x-1n);for(let v of a){if(!map.has(v)){map.set(v,all.length);all.push(v);}if(all.length===M)break}}
const fac=[1n];for(let i=1;i<=18;i++)fac.push(fac.at(-1)*BigInt(i));
function weight(x){let w=1n,total=0;while(x){let n=Number(x&31n);total+=n;assert(n<=18,"factorial");w*=fac[n];x>>=5n;}assert(total<=18&&fac[18]%w===0n,"weight");return fac[18]/w}
let partialL=0n,partialR=0n,countL=0,countR=0,nonzeroL=0;
for(let i=0;i<M;i++){const x=all[i];for(let [side,y] of [[0,L(x)],[1,R(x)]]){let j=map.get(y);if(j===undefined)continue;let ww=weight(x);assert(ww===weight(y),"shift weight");let d=q[i]-q[j];if(side===0){partialL+=ww*d*d;countL++;if(d)nonzeroL++;}else{partialR+=ww*d*d;countR++;}}}
assert(partialL===partialR&&countL===countR,"inverse shifts");
let Z=19917828612819310028573430960272843405899388753350656n;
assert(partialL===9359021729851807345441390941264885076211310301486080n&&countL===4008,"partial norm");
const tq=2n*Z-partialL,td=2n*Z,ceil=(n,d)=>(n+d-1n)/d;
let Tceil=ceil(tq*10n**12n,td);
assert(Tceil===765059186125n,"Tceil");
// rational pi upper using Machin π=16 atan(1/5)−4 atan(1/239), 11 odd terms upper and 10 even lower.
const rat=(a,b=1n)=>{assert(b>0n,"den");return [a,b]},add=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>rat(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],scale=(a,n,d=1n)=>mul(a,rat(n,d)),pow=(a,k)=>rat(a[0]**BigInt(k),a[1]**BigInt(k)),atan=(n,count)=>{let a=rat(0n);for(let k=0;k<count;k++)a=add(a,rat(k%2?-1n:1n,BigInt(2*k+1)*n**BigInt(2*k+1)));return a};
let piU=sub(scale(atan(5n,11),16n),scale(atan(239n,10),4n)),x=rat(20943951024n,10n**11n);
assert(cmp(scale(x,15n),piU)>0n,"angle upper");
let polynomial=add(sub(pow(x,2),scale(pow(x,4),1n,12n)),scale(pow(x,6),1n,360n)),c=rat(43704799n,10n**9n);
assert(cmp(c,polynomial)>0n,"cos upper");
let width=rat(319713n,10n**12n),bound=add(width,mul(c,rat(Tceil,10n**12n))),target=rat(334371n,10n**7n);
assert(cmp(bound,target)<0n,"gap bound");
let d=rat(15727n,100000n),v=rat(32n,100n),cFar=rat(38n,100n),s=rat(3344n,100000n);
assert(224n*224n>5n*100n*100n,"sqrt5"); // sqrt5 < 2.24 ⇒ (3−sqrt5)/2 > .38.
let trace=sub(add(d,cFar),scale(s,2n)),det=add(sub(mul(mul(d,cFar),v),mul(s,add(d,cFar))),pow(s,2));
assert(cmp(trace,rat(0n))>0n&&cmp(det,rat(0n))>0n&&cmp(d,s)>0n,"far positive");
assert(cmp(trace,rat(47039n,100000n))===0n&&cmp(det,rat(227595680000n,10n**14n))===0n,"far exact");
return {N,M,cursor,partialL:String(partialL),partialR:String(partialR),countL,countR,nonzeroL,Z:String(Z),Tceil:String(Tceil),piUpper:piU.map(String),angleNumerator:x.map(String),cosUpper:c.map(String),gapUpper:bound.map(String),gapThreshold:target.map(String),marginNumerator:String(-cmp(bound,target)),trace:trace.map(String),det:det.map(String)};
}

const fs=require('fs'),crypto=require('crypto');
function blob(path,sha){const b=fs.readFileSync(path);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==sha)throw Error("Git SHA "+path);return JSON.parse(b);}
if(process.argv.length!==5)throw Error('usage node checker.js gen17-first.json ground-peer-results.json gap-peer-results.json');
const q=blob(process.argv[2],'0e7dec20e66adbe8147b449f4c6a528881825569'),g=blob(process.argv[3],'46f4b7379697e1635639e86b21c815396f9a6c09').moments.at(-1),r=blob(process.argv[4],'e72ad142e247a5935e2a3caced763a9c479972b0');
if(g.Z!=='19917828612819310028573430960272843405899388753350656'||g.L!=='-2777270576150'||g.U!=='-2777270256437'||g.width12!=='319713'||r.norm.Z!==g.Z||r.scalar.D!=='15727/100000'||r.scalar.p!=='8/25'||r.scalar.intervals[0].lower6!=='320013'||r.scalar.shift!=='1161/100000')throw Error('inherited pins');
console.log(JSON.stringify(compute(q),null,2));
