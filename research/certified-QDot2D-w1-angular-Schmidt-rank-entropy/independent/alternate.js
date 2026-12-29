function independent(){
const S=10n**80n,T=10n**15n,ceil=(a,b)=>(a+b-1n)/b,check=(b,m)=>{if(!b)throw Error(m)};
function atan(d){let lo=0n,hi=0n;for(let j=0;j<160;j++){let k=BigInt(2*j+1),D=k*d**k,u=ceil(S,D),v=S/D;if(j%2){lo-=u;hi-=v}else{lo+=v;hi+=u}}return [lo,hi+ceil(S,321n*d**321n)]}
let a=atan(2n),b=atan(3n),pi=[4n*(a[0]+b[0]),4n*(a[1]+b[1])];
function sqrt(n){let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let b=(a+n/a)>>1n;if(b>=a){check(a*a<=n&&(a+1n)**2n>n,'sqrt');return a}a=b}}
let N=[3n*S+sqrt(2n*S*pi[0]),3n*S+sqrt(2n*S*pi[1])+1n];
let p=[T*S/(12n*N[1]),T*S/(960n*N[1])],pHi=[ceil(T*S,12n*N[0]),ceil(T*S,960n*N[0])];
function minusLogFraction(a,b){check(a*2n>=b&&a<=b,'reduction');let d=b-a,l=0n,h=0n,P=1n,Q=1n;for(let k=1n;k<=300n;k++){P*=d;Q*=b;let num=S*P,den=k*Q;l+=num/den;h+=ceil(num,den)}h+=ceil(S*P*d*b,301n*Q*b*(b-d));return [l,h]}
let ln2=minusLogFraction(1n,2n);
function minusLog(a,b){let k=0n;while(a*2n<b){a*=2n;k++}let z=minusLogFraction(a,b);return [z[0]+k*ln2[0],z[1]+k*ln2[1]]}
let A=2n*p[0],B=2n*p[1],v=[[A,B,T-A-B],[T-B,B,0n],[A,T-A,0n]];
function entropy(v){let l=0n,h=0n;for(let x of v)if(x){let z=minusLog(x,T);l+=x*z[0];h+=x*z[1]}return [l/ln2[1]+v[0]+v[1],ceil(h,ln2[0])+v[0]+v[1]]}
let E=v.map(entropy),low=E.reduce((a,b)=>a<b[0]?a:b[0],E[0][0]);check(low>150000000000000n&&low>77170126762903n,'gate');
return JSON.parse(JSON.stringify({scale:T,internalScale:S,pi,N,p,pHi,v,E,low,gain:low-77170126762903n},(_,x)=>typeof x==='bigint'?String(x):x))}
if(typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(independent(),null,2));