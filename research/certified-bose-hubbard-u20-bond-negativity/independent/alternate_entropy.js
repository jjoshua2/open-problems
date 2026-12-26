function altEntropy(input,expected){
const S=10n**72n,O=10n**12n,assert=(x,m)=>{if(!x)throw Error(m)},floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b),f=(a,b)=>floor(a*b,S),c=(a,b)=>ceil(a*b,S),divlo=(a,b)=>floor(a*S,b),divhi=(a,b)=>ceil(a*S,b),r=(a,b=1)=>floor(BigInt(a)*S,BigInt(b)),mx=(a,b)=>a>b?a:b;
function positiveSmall(x){assert(x>=0n&&x<=S,'small');let l=S,u=S,tl=S,tu=S;for(let k=1n;k<=95n;k++){tl=floor(tl*x,k*S);tu=ceil(tu*x,k*S);l+=tl;u+=tu}u+=2n*ceil(tu*x,96n*S);return [l,u]}
let [el,eu]=positiveSmall(S),powL=[S],powU=[S];for(let i=1;i<=170;i++){powL.push(f(powL[i-1],el));powU.push(c(powU[i-1],eu))}assert(powL[170]>S*S,'tail');let cache=new Map;
function eNeg(x){assert(x>=0n,'exp');if(x>=170n*S)return 1n;let k=x.toString();if(cache.has(k))return cache.get(k);let j=Number(x/S),y=x%S,[a]=positiveSmall(y),z=divhi(S,f(a,powL[j]));cache.set(k,z);return z}
function atanh(y){let x=divhi(y-S,y+S),xx=c(x,x),v=x,z=0n;for(let k=1n;k<=201n;k+=2n){z+=ceil(v,k);v=c(v,xx)}return 2n*(z+ceil(v*S,203n*(S-xx)))}let ln2=atanh(2n*S);
function ln(y){assert(y>=S,'ln');let n=0n;while(y>2n*S){y=ceil(y,2n);n++}return atanh(y)+n*ln2}
function parse(s){s=String(s);if(s.includes('/')){let [a,b]=s.split('/');return r(a,b)}let [a,b='']=s.split('.');return r(a+b,10n**BigInt(b.length))}

let out=[];for(let a of [input.primary,...input.heldout]){let old=a===input.primary?expected.entropy:expected.heldout.find(z=>z.anchor.id===a.id).thermal,U=parse(a.upper),L=parse(a.L),delta=parse(a.delta),Z=S;for(let n=0;n<=a.N;n++)if(n!==1)Z+=eNeg(BigInt((n-1)**2)*5n*S/2n);let z=ln(Z),rows=[];for(let r0 of old){let T=parse(r0.T),den=delta-5n*T;assert(den>0n,'den');let d=divhi(U-L+c(T,z),den),e=U+c(T,z+5n*d),ds=ceil(d*10n**30n,S),es=ceil(e*10n**30n,S);assert(ds<=BigInt(r0.d)&&es<=BigInt(r0.e),'entropy unsafe');rows.push({T:r0.T,d:String(ds),e:String(es),same:ds===BigInt(r0.d)&&es===BigInt(r0.e)})}out.push({id:a.id,rows})}return out;}
