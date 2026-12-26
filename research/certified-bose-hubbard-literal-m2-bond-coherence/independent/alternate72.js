function altBose(input,expected){
const S=10n**72n,O=10n**12n,assert=(x,m)=>{if(!x)throw Error(m)},floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b),f=(a,b)=>floor(a*b,S),c=(a,b)=>ceil(a*b,S),divlo=(a,b)=>floor(a*S,b),divhi=(a,b)=>ceil(a*S,b),r=(a,b=1)=>floor(BigInt(a)*S,BigInt(b)),mx=(a,b)=>a>b?a:b;
function positiveSmall(x){assert(x>=0n&&x<=S,'small');let l=S,u=S,tl=S,tu=S;for(let k=1n;k<=95n;k++){tl=floor(tl*x,k*S);tu=ceil(tu*x,k*S);l+=tl;u+=tu}u+=2n*ceil(tu*x,96n*S);return [l,u]}
let [el,eu]=positiveSmall(S),powL=[S],powU=[S];for(let i=1;i<=170;i++){powL.push(f(powL[i-1],el));powU.push(c(powU[i-1],eu))}assert(powL[170]>S*S,'tail');let cache=new Map;
function eNeg(x){assert(x>=0n,'exp');if(x>=170n*S)return 1n;let k=x.toString();if(cache.has(k))return cache.get(k);let j=Number(x/S),y=x%S,[a]=positiveSmall(y),z=divhi(S,f(a,powL[j]));cache.set(k,z);return z}
function atanh(y){let x=divhi(y-S,y+S),xx=c(x,x),v=x,z=0n;for(let k=1n;k<=201n;k+=2n){z+=ceil(v,k);v=c(v,xx)}return 2n*(z+ceil(v*S,203n*(S-xx)))}let ln2=atanh(2n*S);
function ln(y){assert(y>=S,'ln');let n=0n;while(y>2n*S){y=ceil(y,2n);n++}return atanh(y)+n*ln2}
function parse(s){s=String(s);if(s.includes('/')){let [a,b]=s.split('/');return r(a,b)}let [a,b='']=s.split('.');return r(a+b,10n**BigInt(b.length))}
let out=[];let total=0,strict=0,rescues=0,gains=0;const disp=x=>String(floor(x*O,S)),sqrt2=1414213562373095048801688724209698078569671875376948073176679737990732479n;assert(sqrt2*sqrt2>=2n*S*S,'sqrt');
for(let row of input){let N=row.N,U=parse(row.U),up=parse(row.ratio),cs=[];for(let k of [12,13,14,15,16,18,20,22,24,26,28,30]){let a=U-12n*S-r(k,4),b=U-ceil(192n*S,BigInt(k));if(a>=0n&&b>=0n)cs.push([k,a,b])}if(!cs.length){out.push({id:row.id,eligible:false});continue}let ref=expected.rows.find(x=>x.id===row.id),dim=1n;for(let j=1;j<=N;j++)dim=dim*BigInt(N+j-1)/BigInt(j);assert(String(dim)===ref.dim,'dim');
function k2(fl){return mx(0n,fl-up)}
function event(k){let coh=floor(k*S,8n*sqrt2),prob=f(coh,coh);return {k2:disp(k),coherence:disp(coh),joint02:disp(prob)}}
let ground=event(-up);for(let k of Object.keys(ground))assert(ground[k]===ref.ground[k],'ground '+row.id+' '+k);let ans={id:row.id,ground,rows:[]};
for(let old of ref.rows){let t=parse(old.T),best=null;for(let [k,a,b] of cs){let z=S+eNeg(divlo(a/2n,t));for(let m=1;m<N;m++)z+=eNeg(divlo(a*BigInt(m)/2n+b*BigInt(m*(m-1)/2),t));let fl=-c(t,ln(z));if(!best||fl>best.fl)best={k,a,b,fl}}
assert(best.k+'/4'===old.c,'c');let prod=best.fl,fl=prod,canonical=null;
if(N<=100){let {a,b}=best;let w=Array.from({length:N},(_,m)=>eNeg(divlo(b*BigInt(m*(m-1)/2),t))),pr=[S,...Array(N-1).fill(0n)],Z=0n,bin=[1n];for(let k=1;k<=N;k++)bin.push(bin[k-1]*BigInt(N-k+1)/BigInt(k));
for(let occ=1;occ<=N;occ++){let p=N-occ,nx=Array(p+1).fill(0n);for(let i=0;i<pr.length&&i<=p;i++)for(let j=0;i+j<=p;j++)nx[i+j]+=c(pr[i],w[j]);Z+=bin[p]*c(nx[p],eNeg(divlo(a*BigInt(p),t)));pr=nx;}canonical=-ceil(c(t,ln(Z)),BigInt(N));fl=mx(fl,canonical);}
let ev=event(k2(fl)),base=k2(-ceil(c(t,ln(dim*S)),BigInt(N))),kp=k2(prod);let fields={...ev,Fno2Lower:disp(fl),entropyK2:disp(base),prodLower:disp(prod),productK2:disp(kp)};if(canonical!==null)fields.canon=disp(canonical);
for(let [k,v] of Object.entries(fields)){let target=k==='canon'?old.canon.fl:old[k];assert(BigInt(v)>=BigInt(target),row.id+' '+old.T+' '+k+' '+v+' < '+target)}
assert((k2(fl)>base)===old.strict&&(k2(fl)>0n)===old.positive,'flag');
total++;strict+=Number(old.strict);rescues+=Number(old.positive&&base===0n);gains+=Number(k2(fl)>kp);ans.rows.push({T:old.T,...fields,strict:k2(fl)>base,positive:k2(fl)>0n,canonStrict:k2(fl)>kp});}
out.push(ans);}
return {counts:{total,strict,rescues,gains},out};}
