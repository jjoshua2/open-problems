function tfiAuditData(){
const R=10n**70n,F=(a,b)=>a<0n?-((-a+b-1n)/b):a/b,C=(a,b)=>-F(-a,b),abs=x=>x<0n?-x:x;function rt(n){let lo=0n,hi=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(hi-lo>1n){let m=(lo+hi)/2n;if(m*m<=n)lo=m;else hi=m}return lo}
function atan(q){let lo=0n,hi=0n;for(let j=0;j<180;j++){let d=BigInt(2*j+1)*BigInt(q)**BigInt(2*j+1),a=F(R,d),b=C(R,d);if(j%2){lo-=b;hi-=a}else{lo+=a;hi+=b}}return[lo,hi+C(R,361n*BigInt(q)**361n)]}
let A=atan(5),B=atan(239),pl=16n*A[0]-4n*B[1],ph=16n*A[1]-4n*B[0];
function trig(z,sine){let lo=0n,hi=0n,f=1n,start=sine?1:0;for(let j=0;j<=60;j++){let k=2*j+start;if(j)f*=BigInt(k*(k-1));let a=F(z**BigInt(k)*R,R**BigInt(k)*f),b=C(z**BigInt(k)*R,R**BigInt(k)*f);if(j%2){lo-=b;hi-=a}else{lo+=a;hi+=b}}
let k=122+start;f*=BigInt(k*(k-1));let rem=C(z**BigInt(k)*R,R**BigInt(k)*f);return[lo-rem,hi]}
function sin(a,b){if(a<0||2*a>b)throw Error("sin range");let l=F(pl*BigInt(a),BigInt(b)),h=C(ph*BigInt(a),BigInt(b));return[trig(l,true)[0],trig(h,true)[1]]}
function cos(a,b){a=((a%(2*b))+2*b)%(2*b);if(a>b)a=2*b-a;if(a===0)return[R,R];if(a===b)return[-R,-R];let l=F(pl*BigInt(a),BigInt(b)),h=C(ph*BigInt(a),BigInt(b));return[trig(h,false)[0],trig(l,false)[1]]}
function epsOpen(N){return Array.from({length:N},(_,j)=>sin(2*j+1,4*N+2).map(x=>4n*x))}
function epsPer(N,h2,anti){let out=[];for(let j=0;j<N;j++){let [l,u]=cos(2*j+anti,N),H=BigInt(h2),lo=(H*H+4n)*R-4n*H*u,hi=(H*H+4n)*R-4n*H*l; // epsilon² =4(h²+1−2hcos) = h2²+4−4h2cos
if(lo<0n)lo=0n;if(hi<0n)throw Error("rad");let a=rt(lo*R),b=rt(hi*R);if(b*b<hi*R)b++;out.push([a,b])}if(h2===2&&!anti)out[0]=[0n,0n];return out}
function base(e){return[F(-e.reduce((s,x)=>s+x[1],0n),2n),C(-e.reduce((s,x)=>s+x[0],0n),2n)]}
function add(x,y){return[x[0]+y[0],x[1]+y[1]]}
function sub(x,y){return[x[0]-y[1],x[1]-y[0]]}
function show(x,D=10n**30n){return [String(F(x[0]*D,R)),String(C(x[1]*D,R))]}
return{R,pl,ph,epsOpen,epsPer,base,add,sub,show}
}