function run(){
const S=10n**40n,TG=10000n;
const fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b);
const rat=(p,q=1n)=>[fl(p*S,q),ce(p*S,q)],I=x=>rat(x),add=([a,b],[c,d])=>[a+c,b+d],neg=([a,b])=>[-b,-a],sub=(a,b)=>add(a,neg(b));
function mul([a,b],[c,d]){let x=[a*c,a*d,b*c,b*d];return[fl(x.reduce((a,b)=>a<b?a:b),S),ce(x.reduce((a,b)=>a>b?a:b),S)]}
const div=([a,b],q)=>[fl(a,q),ce(b,q)],inv=([a,b])=>{if(a<=0n)throw Error("inv");return[fl(S*S,b),ce(S*S,a)]};
const scale=(a,n)=>mul(a,I(n));function isqrt(n){if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let b=(a+n/a)/2n;if(b>=a)return a;a=b}}
function sqrt([l,h]){if(l<0n)throw Error("sqrt");let a=isqrt(l*S),b=isqrt(h*S);return[a,b*b===h*S?b:b+1n]}
function exneg(x){let t=I(1n),sum=t;for(let k=1n;k<=80n;k++){t=div(mul(t,x),k);sum=add(sum,t)}t=div(mul(t,x),81n);let tail=mul(t,inv(sub(I(1n),div(x,82n))));return inv([sum[0],sum[1]+tail[1]])}
function atanhLog(p,q){let z=rat(p-q,p+q),z2=mul(z,z),t=z,sum=[0n,0n];for(let k=0n;k<80n;k++){sum=add(sum,div(t,2n*k+1n));t=mul(t,z2)}let tail=mul(div(t,161n),inv(sub(I(1n),z2)));return scale([sum[0],sum[1]+tail[1]],2n)}
const log2=atanhLog(2n,1n);
function logpoint(p,q){if(p<=0n||q<=0n)throw Error("log");let k=0n;while(p<q){p*=2n;k--}while(p>=2n*q){q*=2n;k++}return add(atanhLog(p,q),scale(log2,k))}
function log([a,b]){return [logpoint(a,S)[0],logpoint(b,S)[1]]}
const rt2=sqrt(I(2n)),off8=[sub(I(2n),rt2),add(I(2n),rt2)],a=sqrt(sub(I(2n),rt2)),b=sqrt(add(I(2n),rt2)),off16=[sub(I(2n),b),sub(I(2n),a),add(I(2n),a),add(I(2n),b)];
const K8=scale(add(...off8.map(sqrt)),2n),K16=scale(off16.map(sqrt).reduce(add,[0n,0n]),2n);
const datum=[
{id:"P4spinful",n:4n,w:4n,D:36n,Cnew:rat(-9763297828555n,10n**12n),Cold:rat(-256n,25n),U:rat(-10291988626865n,10n**12n),K:I(4n),A:I(8n),shift:I(4n)},
{id:"P6",n:6n,w:1n,D:20n,Cnew:rat(-8024142418337n,10n**12n),Cold:rat(-8228515625n,10n**9n),U:rat(-8584287186261n,10n**12n),K:I(4n),A:rat(27n,4n),shift:rat(27n,8n)},
{id:"AP8",n:8n,w:1n,D:70n,Cnew:rat(-10691606481268n,10n**12n),Cold:rat(-1096875n,100000n),U:rat(-11388161391493n,10n**12n),K:K8,A:I(9n),shift:rat(9n,2n)},
{id:"AP16",n:16n,w:1n,D:12870n,Cnew:rat(-21381233652688n,10n**12n),Cold:rat(-194n,9n),U:rat(-22303858429643n,10n**12n),K:K16,A:I(18n),shift:I(9n)}];
const grid=[[1n,4n],[1n,2n],[3n,4n],[1n,1n],[3n,2n],[2n,1n],[3n,1n],[4n,1n]];
const ref=grid.map(([p,q])=>{let s=rat(p,q),ex=exneg(s),osc=neg(log(sub(I(1n),ex)));return{p,q,s,ex,osc}});
function max(a,b){return a>b?a:b}function min(a,b){return a<b?a:b}
const rows=[];
for(let z of datum){let modes=[],lg=logpoint(z.D,1n);for(let [type,C,m]of [["oldRelative",z.Cold,z.n-1n],["newRelative",z.Cnew,z.n-1n],["newFull",z.Cnew,z.n]]){let arr=[],Delta=sub(C,z.U),R=add(add(C,z.K),z.A);for(let r of ref){let beta=div(r.s,z.w),B=add(add(mul(beta,R),lg),scale(r.osc,m));let Q=mul(Delta,inv(B)),cap=inv(beta),limit=[min(Q[0],cap[0]),min(Q[1],cap[1])];arr.push({p:r.p,q:r.q,beta,B,limit})}
let low=arr.reduce((a,b)=>max(a,b.limit[0]),0n),high=arr.reduce((a,b)=>max(a,b.limit[1]),0n),winner=arr.findIndex(a=>a.limit[0]===low),t=ce(low*TG,S)-1n,next=t+1n;let best=arr[winner];let margin=sub(Delta,mul(rat(t,TG),best.B));
if(margin[0]<=0n||mul(rat(t,TG),best.beta)[1]>=S||next*S<=high*TG)throw Error("grid proof"+z.id+type);
modes.push({type,Delta,R,arr,threshold:[low,high],winner,t,next,margin,allNextNonwin:true})}
let old=modes[0].threshold,newr=modes[1].threshold,full=modes[2].threshold;
let gain=newr[0]-old[1],ratio=mul(newr,inv(old)),uniformGain=newr[0]-full[1];
rows.push({id:z.id,D:z.D,K:z.K,Cnew:z.Cnew,Cold:z.Cold,U:z.U,A:z.A,shift:z.shift,lg,modes,gain,ratio,uniformGain,material:gain>=S/200n&&ratio[0]>=11n*S/10n})}
return JSON.parse(JSON.stringify({S,TG,ref,rows},(_,v)=>typeof v==="bigint"?String(v):v))
}
console.log(JSON.stringify(run(),null,2));
