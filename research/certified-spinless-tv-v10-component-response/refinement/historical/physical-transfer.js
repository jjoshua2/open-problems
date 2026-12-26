function physical(R,Udirect){const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let d=gcd(a,b);return[a/d,b/d]},add=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],fmt=a=>a.join("/");
let a=1372n,b=1000000n,num=b*b*BigInt(R.Hpp)+2n*a*b*BigInt(R.Hpq)+a*a*BigInt(R.Hqq),den=b*b*BigInt(R.Gpp)+a*a*BigInt(R.Gqq),U=Udirect?q(...Udirect.split('/')):q(num,den);let D=1n;for(let i=1n;i<=13n;i++)D=D*(36n-i+1n)/i;
function expLower(v){let t=q(1),s=t;for(let j=1;j<=80;j++){t=mul(t,q(v,j));s=add(s,t)}return s}
if(cmp(expLower(10),q(21600))<=0n||cmp(expLower(12),q(D-21600n,21600))<=0n||cmp(expLower(20),q(100000000))<=0n)throw Error('log bounds');
const scale=100000000n,rows=[];for(let T of [q(0),q(1,100),q(1,40),q(1,20),q(1,10),q(3,20),q(1,5),q(11,50),q(23,100),q(29,125),q(233,1000),q(237,1000),q(238,1000),q(239,1000),q(6,25)]){
function pass(k){if(k===0n){return cmp(sub(sub(q(-5),mul(T,q(10))),U),q(0))>0n}let p=q(k,scale),d=sub(sub(sub(q(-5),mul(q(1229,125),p)),mul(T,add(q(10),mul(q(33),p)))),U);return d[0]>0n&&cmp(mul(d,d),mul(q(432),mul(p,sub(q(1),p))))>0n}
let lo=0n,hi=scale/2n;if(!pass(0n)){rows.push({T:fmt(T),pLower:'0/1',strict:false});continue}while(hi-lo>1n){let m=(lo+hi)/2n;if(pass(m))lo=m;else hi=m}rows.push({T:fmt(T),pLower:fmt(q(lo,scale)),CperSiteLower:fmt(q(lo,36n*scale)),strict:lo>0n,nextFail:!pass(lo+1n)})}
return{U:fmt(U),num:String(num),den:String(den),D:String(D),Pdim:21600,Qdim:String(D-21600n),rows}}
