function independent(p,r){
const S=10n**105n, M=10n**15n, fail=(x,m)=>{if(!x)throw Error(m)},F=(a,b)=>{fail(b>0n,"denom");return a/b-(a<0n&&a%b!==0n?1n:0n)},C=(a,b)=>-F(-a,b),I=(a,b=1n)=>[F(BigInt(a)*S,BigInt(b)),C(BigInt(a)*S,BigInt(b))],Z=I(0),O=I(1),plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>plus(a,neg(b)),mul=(a,b)=>{let z=a.flatMap(x=>b.map(y=>x*y)).sort((x,y)=>x<y?-1:x>y?1:0);return[F(z[0],S),C(z[3],S)]},div=(a,b)=>{fail(b[0]>0n,"positive divisor");let lo=a.flatMap(x=>b.map(y=>F(x*S,y))),hi=a.flatMap(x=>b.map(y=>C(x*S,y)));return[lo.reduce((x,y)=>x<y?x:y),hi.reduce((x,y)=>x>y?x:y)]},scale=(a,n,d=1n)=>mul(a,I(n,d)),pow=(a,k)=>{let z=O;for(let i=0;i<k;i++)z=mul(z,a);return z},parse=x=>{let s=String(x);if(s.includes("/"))return I(...s.split("/").map(BigInt));let [a,b=""]=s.split(".");return I(BigInt(a+b),10n**BigInt(b.length))};
function isqrt(n){fail(n>=0n,"sqrt");let lo=0n,hi=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(hi-lo>1n){let m=(hi+lo)/2n;if(m*m<=n)lo=m;else hi=m}fail(lo*lo<=n&&(lo+1n)*(lo+1n)>n,"root witness");return lo}
function sqrt(a){let lo=isqrt(a[0]*S),hi=isqrt(a[1]*S);return[lo,hi+(hi*hi===a[1]*S?0n:1n)]}
function atan(n){let sum=Z;for(let k=0;k<180;k++)sum=plus(sum,I(k%2?-1:1,BigInt(2*k+1)*BigInt(n)**BigInt(2*k+1)));return[sum[0],sum[1]+I(1,361n*BigInt(n)**361n)[1]]}
const pi=scale(plus(atan(2),atan(3)),4),w=parse(p.w),lam=div(O,sqrt(w));fail(p.a.length===20&&p.q.length===20&&p.q.every(Number.isSafeInteger),"trial");
const fact=n=>{let v=1n;for(let j=2;j<=n;j++)v*=BigInt(j);return v},df=n=>{let v=1n;for(let j=n;j>=1;j-=2)v*=BigInt(j);return v};
function moment(k,s){if(k%2===0){let j=k/2;return div(I(fact(j),2),pow(s,j+1))}let j=(k+1)/2;return mul(div(I(df(2*j-1),2n**BigInt(j+1)),pow(s,j)),sqrt(div(pi,s)))}
let N=Z,H=Z,HH=Z,Hop=Z,pairs=0;let a=p.a.map(parse),q=p.q.map(BigInt);
function action(a){return [lam,scale(a,8),Z,sub(I(1,4),scale(pow(a,2),4))]}
for(let i=0;i<a.length;i++)for(let j=0;j<a.length;j++){
let s=plus(a[i],a[j]),m=Array.from({length:7},(_,k)=>moment(k,s)), v=q[i]*q[j];pairs++;
let h=plus(plus(scale(m[0],2),scale(mul(s,m[2]),-2)),mul(plus(scale(mul(a[i],a[j]),4),I(1,4)),m[4]));h=plus(h,mul(lam,m[1]));N=plus(N,scale(m[2],v));H=plus(H,scale(h,v));let ci=action(a[i]),cj=action(a[j]),hh=Z,ho=Z;for(let k of [0,1,3]){ho=plus(ho,mul(cj[k],m[k+1]));for(let l of [0,1,3])hh=plus(hh,mul(mul(ci[k],cj[l]),m[k+l]))}HH=plus(HH,scale(hh,v));Hop=plus(Hop,scale(ho,v))}
let overlaps=(a,b)=>a[0]<=b[1]&&b[0]<=a[1];fail(overlaps(H,Hop),"gradient and action expectations disagree");fail(N[0]>0n,"norm");
function contains(a,b,scale){return BigInt(a[0])*S<=b[0]*scale&&BigInt(a[1])*S>=b[1]*scale}
for(let [k,v] of [["exactN",N],["exactH",H],["exactH2",HH],["pi",pi]])fail(contains(r[k],v,10n**70n),k+" raw enclosure");
let E=div(H,N),E2=div(HH,N),varI=sub(E2,mul(E,E)),x0=parse(p.tangent),c=sub(I(1,4),div(lam,scale(pow(x0,3),2))),shift=div(scale(lam,3),scale(x0,2));fail(c[0]>0n,"oscillator coeff");
let B0=plus(scale(sqrt(c),6),shift),B1=plus(scale(sqrt(c),8),shift),den=sub(B1,E);fail(den[0]>0n&&varI[0]>=0n,"Temple gap/variance");
let lower=sub(E,div(varI,den)),totalU=mul(w,plus(O,E)),totalL=mul(w,plus(O,lower)),groundL=parse(p.L),groundU=parse(p.U),gapL=sub(totalL,groundU),gapU=sub(totalU,groundL),rad=mul(w,plus(O,B0)),com=plus(groundL,w),marginR=sub(rad,totalU),marginC=sub(com,totalU),free=sub(scale(w,4),totalU),vir=div(w,scale(E,2));
const floor=a=>String(F(a[0]*M,S)),ceil=a=>String(C(a[1]*M,S)),out=a=>[floor(a),ceil(a)];let summaries={lambda:out(lam),Erel1:out(E),Erel1squared:out(E2),varianceUpper:ceil(varI),c0:out(c),radialFirstPole:out(B0),m1SecondPole:out(B1),templeDen:floor(den),templeRelLower:floor(lower),tripletTotalUpper:ceil(totalU),tripletTotalLower:floor(totalL),ground15:[floor(groundL),ceil(groundU)],m0RadTotalLower:floor(rad),comPoleLower:floor(com),marginRadLower:floor(marginR),marginComLower:floor(marginC),freeM0RadPoleLower:floor(scale(w,4)),freeRadMarginLower:floor(free),groundToM1VirialLower:floor(vir),gapUpper:ceil(gapU),gapLower:floor(gapL)};
for(let [k,v] of Object.entries(summaries))fail(JSON.stringify(v)===JSON.stringify(r[k]),k+" endpoint mismatch "+JSON.stringify(v)+" vs "+JSON.stringify(r[k]));
fail(gapL[0]>vir[1]&&marginR[0]>S/10000n&&marginC[0]>S/10000n,"gate");fail((free[0]>=S/10000n)===r.freeRadPass,"free control");
return {w:p.w,pairs,rawContained:4,gradientActionOverlap:true,endpoints:Object.keys(summaries).length,...summaries};
}