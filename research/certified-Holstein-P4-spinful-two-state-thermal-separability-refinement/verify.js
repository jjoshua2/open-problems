function refine(prior){
const S=10n**40n,T=10000n,D=10n**12n;
const fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),rat=(p,q=1n)=>[fl(p*S,q),ce(p*S,q)],I=n=>rat(n),add=([a,b],[c,d])=>[a+c,b+d],neg=([a,b])=>[-b,-a],sub=(a,b)=>add(a,neg(b));
function mul([a,b],[c,d]){let x=[a*c,a*d,b*c,b*d];return[fl(x.reduce((a,b)=>a<b?a:b),S),ce(x.reduce((a,b)=>a>b?a:b),S)]}
const div=([a,b],q)=>[fl(a,q),ce(b,q)],inv=([a,b])=>{if(a<=0n)throw Error("inv");return[fl(S*S,b),ce(S*S,a)]},scale=(a,n)=>mul(a,I(n));
function exneg(x){let t=I(1n),sum=t;for(let k=1n;k<=80n;k++){t=div(mul(t,x),k);sum=add(sum,t)}t=div(mul(t,x),81n);let tail=mul(t,inv(sub(I(1n),div(x,82n))));return inv([sum[0],sum[1]+tail[1]])}
function logR(p,q){let z=rat(p-q,p+q),z2=mul(z,z),t=z,sum=[0n,0n];for(let k=0n;k<80n;k++){sum=add(sum,div(t,2n*k+1n));t=mul(t,z2)}let tail=mul(div(t,161n),inv(sub(I(1n),z2)));return scale([sum[0],sum[1]+tail[1]],2n)}
const log2=logR(2n,1n),log=([l,h])=>[logR(l,S)[0],logR(h,S)[1]];
// reconstruct exact prior B from saved reviewed author 40-digit intervals
let z=prior.rows.find(x=>x.id==="P4spinful"),refs=z.modes.find(x=>x.type==="newRelative").arr;
const U0=-10291988626865n,U1=-10201827785264n,C=-9763297828555n,delta=rat(U1-U0,D),gap=rat(C-U0,D);
let arr=[];function evalT(B,t){let temp=rat(t,T),ex=exneg(mul(delta,inv(temp))),bonus=mul(temp,log(add(I(1n),ex))),margin=add(sub(gap,mul(temp,B)),bonus);return {t,temp,ex,bonus,margin}}
for(let r of refs){let B=r.B.map(BigInt),beta=r.beta.map(BigInt);if(B[0]<=log2[1]||mul(beta,rat(1n,5n))[1]>=S)throw Error("monotonic");
let lo=1028n,hi=2000n,l=evalT(B,lo),h=evalT(B,hi),history=[l,h];if(h.margin[1]>=0n)throw Error("cap");if(l.margin[1]<0n){arr.push({p:r.p,q:r.q,B,history,nonwinAtBaseline:true,lo:null});continue}
if(l.margin[0]<=0n)throw Error("ambiguous baseline");while(hi-lo>1n){let m=(lo+hi)/2n,x=evalT(B,m);history.push(x);if(x.margin[0]>0n)lo=m;else if(x.margin[1]<0n)hi=m;else throw Error("ambiguous")}arr.push({p:r.p,q:r.q,B,history,lo,hi,loMargin:evalT(B,lo).margin,hiMargin:evalT(B,hi).margin})}
let best=arr.reduce((a,b)=>b.lo!==null&&b.lo>a.lo?b:a, {lo:0n}),t=best.lo,next=t+1n;
let nexts=arr.map(r=>({p:r.p,q:r.q,...evalT(r.B,next)}));if(nexts.some(r=>r.margin[1]>=0n))throw Error("next fails");
let gain=t-1028n;return JSON.parse(JSON.stringify({S,prior:"c4df47c522566a8172d071b8757e16b2184d6f6c",U0,U1,C,delta,gap,arr,best:[best.p,best.q],T:t,next,nexts,gain,relativeGain:rat(gain,1028n),material:gain>=50n||100n*gain>=5n*1028n},(_,v)=>typeof v==='bigint'?String(v):v))
}
console.log(JSON.stringify(refine(JSON.parse(require('fs').readFileSync(process.argv[2],'utf8'))),null,2));
