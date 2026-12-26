// Standard exact BigInt interval arithmetic, no floating numerics except array indices.
const S=10n**48n, OUT=10n**12n, assert=(q,m)=>{if(!q)throw Error(m)};
const floor=(a,b)=>{assert(b>0n,'den');return a>=0n?a/b:-((-a+b-1n)/b)},ceil=(a,b)=>-floor(-a,b);
const ml=(a,b)=>floor(a*b,S),mu=(a,b)=>ceil(a*b,S),dl=(a,b)=>floor(a*S,b),du=(a,b)=>ceil(a*S,b);
const min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b, abs=a=>a<0n?-a:a;
function fx(x,u=false){x=String(x);let a,b;if(x.includes('/'))[a,b]=x.split('/').map(BigInt);else{let neg=x.startsWith('-');if(neg)x=x.slice(1);let [w,f=""]=x.split('.');a=BigInt((w||"0")+f)*(neg?-1n:1n);b=10n**BigInt(f.length)}return u?du(a,b):dl(a,b)}
function sqrtL(a){assert(a>=0n,'sqrt');let n=a*S;if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}
function expPos(x,up){assert(x>=0n,'exp+');let n=0;while(x>S){x=up?ceil(x,2n):floor(x,2n);n++}let a=S,s=S;
for(let j=1n;j<=80n;j++){a=up?ceil(a*x,S*j):floor(a*x,S*j);s+=a}
if(up)s+=2n*ceil(a*x,S*81n);while(n--)s=up?mu(s,s):ml(s,s);return s}
function expL(x){return x>=0n?expPos(x,false):dl(S,expPos(-x,true))}
function expU(x){if(x>=0n)return expPos(x,true);return du(S,expPos(-x,false))}
function lnUnit(a,b,up){assert(a>=b&&a<=2n*b,'ln unit');let x=up?du(a-b,a+b):dl(a-b,a+b), x2=up?mu(x,x):ml(x,x),p=x,s=0n;for(let j=1n;j<=111n;j+=2n){s+=2n*(up?ceil(p,j):floor(p,j));p=up?mu(p,x2):ml(p,x2)}if(up)s+=2n*du(p,113n*(S-x2));return s}
const L2=lnUnit(2n,1n,false),U2=lnUnit(2n,1n,true);
function ln(x,up){assert(x>0n,'ln');let a=x,b=S,k=0n;while(a>2n*b){b*=2n;k++}while(a<b){a*=2n;k--}return k*(up?(k>=0n?U2:L2):(k>=0n?L2:U2))+lnUnit(a,b,up)}
function soft(x,up){let a=abs(x),e=up?expU(-a):expL(-a);return max(x,0n)+ln(S+e,up)}
function atanInv(q){let lo=0n,hi=0n;for(let k=0n;k<100n;k++){let d=(2n*k+1n)*q**(2n*k+1n),a=floor(S,d),b=ceil(S,d);if(k%2n===0n){lo+=a;hi+=b}else{lo-=b;hi-=a}}
hi+=ceil(S,201n*q**201n);return [lo,hi]}
const A5=atanInv(5n),A239=atanInv(239n),PI=[16n*A5[0]-4n*A239[1],16n*A5[1]-4n*A239[0]];
function cosPoint(x){let l=S,u=S,lo=S,hi=S,x2l=ml(x,x),x2u=mu(x,x);for(let j=1n;j<=36n;j++){l=floor(l*x2l,S*(2n*j-1n)*2n*j);u=ceil(u*x2u,S*(2n*j-1n)*2n*j);if(j%2n){lo-=u;hi-=l}else{lo+=l;hi+=u}}
lo-=ceil(u*x2u,S*73n*74n);return [lo,hi]}
const M=128, cosgrid=Array.from({length:M},(_,i)=>{let a=BigInt(2*i+1),b=BigInt(2*M),xl=floor(PI[0]*a,b),xu=ceil(PI[1]*a,b);return [cosPoint(xu)[0],cosPoint(xl)[1]]});
function pressure(T,tau,offset,up){let sum=0n;for(let c of cosgrid){let x=up?du(2n*mu(tau,c[1])-offset,T):dl(2n*ml(tau,c[0])-offset,T);sum+=up?mu(T,soft(x,true)):ml(T,soft(x,false))}
let err=ceil(mu(mu(PI[1],PI[1]),2n*S+du(S,T)),24n*BigInt(M*M));return up?ceil(sum,BigInt(M))+err:floor(sum,BigInt(M))-err}
const TEMP=[".01",".025",".05",".1",".15",".2",".25",".3",".35",".4",".45",".5",".55",".6",".65",".7",".75",".8",".9","1","1.25","1.5","2","3","4","6","8"];
const ALPHA=["0",".01",".02",".03",".04",".05",".06",".07",".08",".09",".1",".12",".16",".2",".25",".3",".4"];
const phonon=T=>{let x=fx(".25"),qL=expL(-du(x,T)),qU=expU(-dl(x,T));return {lo:ml(T,ln(S-qU,false)),hi:mu(T,ln(S-qL,true)),cothU:du(S+qU,S-qU)}}
function oneDimer(T,tau,v){let a=dl(v,2n*T),b=du(v,2n*T),x=dl(tau,T),r=sqrtL(ml(v,v)+16n*ml(tau,tau)),y=dl(r,2n*T);
function coshL(z){return floor(expL(z)+expL(-z),2n)}
let Z=3n*S+3n*expL(-du(v,T))+8n*ml(expL(-b),coshL(x))+2n*ml(expL(-b),coshL(y));
return ml(T,ln(Z,false))/2n}
function solve(records,prior){
let cache=[],rows=[];for(let ts of TEMP){let T=fx(ts),ph=phonon(T),trials=ALPHA.map(a=>{let alpha=fx(a),ep=ml(fx(".2"),alpha)-ml(fx(".25"),ml(alpha,alpha)),tau=expL(-mu(mu(alpha,alpha),ph.cothU));return {a,ep,tau,p:pressure(T,tau,0n,false)}});cache.push({ts,T,ph,trials})}
for(let rec of records){let U=fx(rec.U),u=U-fx(".08"),E=fx(rec.upper,true);
for(let {ts,T,ph,trials} of cache){
let p=pressure(T,S,u/2n,true),pres=ph.lo-fx(".04")-mu(T,U2)-p,coarse=ph.lo-fx(".04")-mu(T,U2)-mu(T,soft(du(2n*S-u/2n,T),true));
let upper=E,method="ground",full=E,df=E,ff=E,prev=E;
for(let z of trials){let v=U-2n*z.ep,d=ph.hi-z.ep-oneDimer(T,z.tau,v),f=ph.hi-z.ep+v/4n-2n*z.p;if(d<df)df=d;if(f<ff)ff=f;
if(d<upper){upper=d;method="dimer:"+z.a}if(f<upper){upper=f;method="free:"+z.a}if(z.a===".4")full=min(E,d)}
for(let x of prior)if(fx(x.U)===U&&fx(x.T)===T){prev=min(prev,fx(x.upper,true));if(prev<upper){upper=prev;method="prior-thermal"}}
let gap=max(0n,pres-upper),old=max(0n,coarse-upper),base=max(0n,pres-min(E,min(full,prev)));
let floorOut=x=>String(floor(x*OUT,S)),ceilOut=x=>String(ceil(x*OUT,S));
rows.push({id:rec.id,T:ts,presL:floorOut(pres),coarseL:floorOut(coarse),upper:ceilOut(upper),ground:ceilOut(E),dimer:ceilOut(df),free:ceilOut(ff),fullLF:ceilOut(full),prior:ceilOut(prev),method,crossL:floorOut(gap),oldRowL:floorOut(old),oldFullTrialL:floorOut(base),bondTD:floorOut(gap/4n),strict:floor(gap*OUT,S)>floor(old*OUT,S),rescue:floor(old*OUT,S)===0n&&floor(gap*OUT,S)>0n,trialGain:floor(gap*OUT,S)>floor(base*OUT,S)})
}}
return rows}

console.log(JSON.stringify(solve([{"id":"HubbardHolstein/chain_inf_e1_U0.2_w0.25_g0.1","upper":"-253123813/200000000","sha":"3dd6eb4774895bd29df0fd5bf330c3fde195405c","U":"0.2"},{"id":"HubbardHolstein/chain_inf_e1_U1_w0.25_g0.1","upper":"-67608249/62500000","sha":"1edec22e864d219845fe7466b662f0839c090f5e","U":"1"},{"id":"HubbardHolstein/chain_inf_e1_U2_w0.25_g0.1","upper":"-221333943/250000000","sha":"4528b024d58a487f591e3c508972028e9506c1b3","U":"2"},{"id":"HubbardHolstein/chain_inf_e1_U3_w0.25_g0.1","upper":"-4566617/6250000","sha":"161ad57010ebadf77a67ef42d3af527995928152","U":"3"},{"id":"HubbardHolstein/chain_inf_e1_U4_w0.25_g0.1","upper":"-153530459/250000000","sha":"29c6972c779ddd63eb8bf1ce1fc9fffad20a7f06","U":"4"},{"id":"HubbardHolstein/chain_inf_e1_U5_w0.25_g0.1","upper":"-105346451/200000000","sha":"7c9a0e2119927f53e8c04d71551181fcbf435854","U":"5"},{"id":"HubbardHolstein/chain_inf_e1_U6_w0.25_g0.1","upper":"-11505947/25000000","sha":"058de1cba6f8053563c0601098bda81661223238","U":"6"},{"id":"HubbardHolstein/chain_inf_e1_U7_w0.25_g0.1","upper":"-204293147/500000000","sha":"994320142304c06f5a964ce248a98c256e0630b1","U":"7"},{"id":"HubbardHolstein/chain_inf_e1_U8_w0.25_g0.1","upper":"-45951739/125000000","sha":"fa10ab4b66b77ff10f2ce7cf1f1bc7ab778a8c9a","U":"8"},{"id":"HubbardHolstein/chain_inf_e1_U9_w0.25_g0.1","upper":"-33447323/100000000","sha":"caa69fe34b42d64d5cf539146df50a3032b7f9f2","U":"9"},{"id":"HubbardHolstein/chain_inf_e1_U10_w0.25_g0.1","upper":"-307200293/1000000000","sha":"50e964788318ca50a5eb443e4607841b457c525b","U":"10"}],[{"U":"1/5","T":"1/4","upper":"-1265619/1000000"},{"U":"1/5","T":"1/2","upper":"-1544387/1000000"},{"U":"1/5","T":"1","upper":"-617229/200000"},{"U":"1/5","T":"2","upper":"-1425893/200000"},{"U":"1/5","T":"4","upper":"-670901/40000"},{"U":"4","T":"1/4","upper":"-614121/1000000"},{"U":"4","T":"1/2","upper":"-101183/100000"},{"U":"4","T":"1","upper":"-248331/100000"},{"U":"4","T":"2","upper":"-1600529/250000"},{"U":"4","T":"4","upper":"-15943471/1000000"}])));
