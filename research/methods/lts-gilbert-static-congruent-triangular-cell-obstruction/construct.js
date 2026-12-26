function construct(N=1024,dn=2477,dd=5000){
const pts=[];const dirs=[[1,0],[0,1],[1,-1],[-1,0],[0,-1],[-1,1]];const rhs=dd*dd*N*N,fac=dn*dn;
function ok(u,v){if(Math.max(Math.abs(2*u+v),Math.abs(u+2*v),Math.abs(u-v))>N)return false;return dirs.every(([a,b])=>{let x=a*N+2*u,y=b*N+2*v;return fac*(x*x+x*y+y*y)<=rhs})}
if(rhs>=2**53||fac*27*N*N>=2**53)throw "safe";
for(let u=-N;u<=N;u++){let lo=null,hi=null;for(let v=-N;v<=N;v++)if(ok(u,v)){if(lo===null)lo=v;hi=v}if(lo!==null){pts.push([u,lo]);if(hi!==lo)pts.push([u,hi])}}
pts.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);let cross=(a,b,c)=>(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);function half(ps){let h=[];for(let p of ps){while(h.length>1&&cross(h.at(-2),h.at(-1),p)<=0)h.pop();h.push(p)}h.pop();return h}let hull=half(pts).concat(half(pts.slice().reverse()));let twice=0n;for(let i=0;i<hull.length;i++){let [a,b]=hull[i],[c,d]=hull[(i+1)%hull.length];twice+=BigInt(a)*BigInt(d)-BigInt(b)*BigInt(c)}
if(twice<=0n)throw "area";for(let p of hull){if(!ok(...p)||!hull.some(q=>q[0]===-p[0]&&q[1]===-p[1]))throw "shape"}
const num=BigInt(dn)**2n*1732050807568n*twice,den=4n*BigInt(dd)**2n*BigInt(N)**2n*10n**12n;
if(1732050807568n**2n>=3n*10n**24n)throw "sqrt";
// log2 < 0.693148 via atanh terms and strict remainder geometric 1/9
let a=0n,b=1n;for(let j=0n;j<12n;j++){const q=(2n*j+1n)*3n**(2n*j+1n);a=a*q+2n*b;b*=q}const q=25n*3n**25n*8n;a=a*q+18n*b;b*=q;if(a*1000000n>=693148n*b)throw "ln";
const l=ceilDiv(693148n*den,num)+1n;
function ceilDiv(a,b){return(a+b-1n)/b}
if(l*num<=693148n*den)throw "lambda";
return {N,dn,dd,hull,twice:String(twice),area:[String(num),String(den)],lambdaMillionths:String(l),lambdaApprox:Number(l)/1e6}
}