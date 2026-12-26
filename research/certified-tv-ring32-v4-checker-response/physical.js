function physical(Ustr){const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let d=gcd(a,b);return[a/d,b/d]},add=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],fmt=a=>a.join("/");
let U=q(...Ustr.split('/')),L=q(-119534,15625),D=1n;for(let i=1n;i<=16n;i++)D=D*(32n-i+1n)/i;
function expLower(v){let t=q(1),s=t;for(let j=1;j<=100;j++){t=mul(t,div(v,q(j)));s=add(s,t)}return s}
if(cmp(expLower(q(7,10)),q(2))<=0n||cmp(expLower(q(20)),q(D-2n,2))<=0n)throw Error('ln');
let rows=[],scale=100000000n;for(let T of [q(0),q(1,20),q(1,10),q(1,5),q(3,10),q(2,5),q(1,2),q(3,5),q(3,4),q(1),q(5,4),q(3,2),q(2),q(3),q(4),q(5),q(53,10)]){
function pass(k){let p=q(k,scale),S=add(q(7,5),mul(q(20),p)),d=sub(sub(mul(L,p),mul(T,S)),U);return d[0]>0n&&cmp(mul(d,d),mul(q(128),mul(p,sub(q(1),p))))>0n}
let lo=0n,hi=scale/2n;if(!pass(lo)){rows.push({T:fmt(T),strict:false,pLower:"0/1"});continue}if(pass(hi)){lo=hi}else while(hi-lo>1n){let m=(lo+hi)/2n;if(pass(m))lo=m;else hi=m}
let p=q(lo,scale);rows.push({T:fmt(T),strict:lo>0n,pLower:fmt(p),pairPerSiteLower:fmt(div(p,q(32))),perfectCheckerUpper:fmt(sub(q(1),p)),MsignSquaredUpper:fmt(sub(q(1),mul(q(15,64),p))),nextFail:lo===scale/2n?null:!pass(lo+1n)})}
return{U:fmt(U),L:fmt(L),dimension:String(D),Pdim:2,Qdim:String(D-2n),rows}}
