
function verify(p){
const S=10n**70n,ck=(a,m)=>{if(!a)throw Error(m)},gcd=(a,b)=>{if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a},F=(a,b)=>a/b-(a<0n&&a%b?1n:0n),C=(a,b)=>-F(-a,b),Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}ck(b>0n,'rational denom');let g=gcd(a,b);return[a/g,b/g]},parse=x=>{let s=String(x);if(s.includes('/')){let[a,b]=s.split('/');return Q(a,b)}let neg=s[0]==='-';if(neg)s=s.slice(1);let [a,b='']=s.split('.');return Q(BigInt((neg?'-':'')+a+b),10n**BigInt(b.length))},add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),sc=(a,b,c=1n)=>mul(a,Q(b,c)),sq=a=>mul(a,a),cube=a=>mul(sq(a),a),zero=Q(0),one=Q(1);
const I=a=>[F(a[0]*S,a[1]),C(a[0]*S,a[1])],ia=(a,b)=>[a[0]+b[0],a[1]+b[1]],ineg=a=>[-a[1],-a[0]],isu=(a,b)=>ia(a,ineg(b)),min=x=>x.reduce((a,b)=>a<b?a:b),max=x=>x.reduce((a,b)=>a>b?a:b),im=(a,b)=>{let z=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[F(min(z),S),C(max(z),S)]},id=(a,b)=>{ck(b[0]>0n,'positive interval denom');return im(a,[F(S*S,b[1]),C(S*S,b[0])])},isc=(a,b,c=1n)=>im(a,I(Q(b,c)));
function root(x){if(x<2n)return x;let q=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let z=(q+x/q)/2n;if(z>=q)return q;q=z}}
function sqrt(a){ck(a[0]>=0n,'sqrt');let l=root(a[0]*S),h=root(a[1]*S);return[l,h+(h*h<a[1]*S?1n:0n)]}
function atan(n,N){let v=zero;for(let j=0;j<N;j++)v=add(v,Q(j%2?-1:1,BigInt(2*j+1)*BigInt(n)**BigInt(2*j+1)));return v}
let pi=[I(sub(sc(atan(5,60),16),sc(atan(239,61),4)))[0],I(sub(sc(atan(5,61),16),sc(atan(239,60),4)))[1]],O=[0n,0n],oneI=[S,S],w=parse(p.w),lambda=id(oneI,sqrt(I(w))),cache=new Map();
function moments(s){let k=s.join('/');if(cache.has(k))return cache.get(k);let v=[I(div(one,sc(s,2))),im(sqrt(id(pi,I(s))),I(div(one,sc(s,4))))];for(let j=0;j<=4;j++)v.push(im(v[j],I(div(Q(j+2),sc(s,2)))));cache.set(k,v);return v}
let a=p.a.map(parse);ck(a.every(x=>x[0]>0n)&&p.q.every(Number.isSafeInteger)&&a.length===p.q.length,'frozen trial');
function coeffs(a){return [lambda,I(sc(a,8)),O,I(sub(Q(1,4),sc(sq(a),4)))]}
let q=p.q.map(BigInt),N=O,H=O,HH=O;
for(let i=0;i<a.length;i++)for(let j=0;j<=i;j++){let m=moments(add(a[i],a[j])),ci=coeffs(a[i]),cj=coeffs(a[j]),h=O,h2=O;for(let k of [0,1,3]){h=ia(h,im(cj[k],m[k+1]));for(let l of [0,1,3])h2=ia(h2,im(im(ci[k],cj[l]),m[k+l]))}let v=q[i]*q[j]*BigInt(i===j?1:2);N=ia(N,isc(m[2],v));H=ia(H,isc(h,v));HH=ia(HH,isc(h2,v));}
ck(N[0]>0n,'positive norm');let E=id(H,N),E2=id(HH,N),varI=isu(E2,im(E,E));ck(E[0]>0n&&varI[1]>=0n,'positive energy/residual');
let t=parse(p.tangent),beta=im(lambda,I(div(one,sc(cube(t),2)))),c0=isu(I(Q(1,4)),beta);ck(c0[0]>0n,'positive tangent oscillator');
let shift=im(lambda,I(div(Q(3),sc(t,2)))),B0=ia(isc(sqrt(c0),6),shift),B1=ia(isc(sqrt(c0),8),shift);
let den=B1[0]-E[1];let temp=null;if(den>0n){let penalty=C(varI[1]*S,den);temp=E[0]-penalty;}
let total=im(ia(oneI,E),I(w)),groundL=I(parse(p.L))[0],groundU=I(parse(p.U))[1],omega=I(w);
let m0RadTotal=im(ia(oneI,B0),omega),comPole=groundL+omega[0],margRad=m0RadTotal[0]-total[1],margCom=comPole-total[1];
// Relative ground virial E=2Vtrap+Vc/2, implies <x^2><=2E_m1. Since H_m1=H_m0+1/x^2 and m1 radial in m0 domain, Jensen gives gap >=(omega)/(2U_rel,m1). No assumed excited state's spin for this independent lower on m1 minus m0.
let vr=im(omega,id(oneI,isc(E,2)))[0],tlow=temp===null?null:im(ia(oneI,[temp,temp]),omega)[0];
let gapL=vr;if(tlow!==null&&tlow-groundU>gapL)gapL=tlow-groundU;let gapU=total[1]-groundL;
let S12=10n**12n,S15=10n**15n,out=(v,k=S15)=>[String(F(v[0]*k,S)),String(C(v[1]*k,S))],floor=(v,k=S15)=>String(F(v*k,S)),ceil=(v,k=S15)=>String(C(v*k,S));
let pass=margRad>=S/10000n&&margCom>=S/10000n;let freeRad=isc(omega,4)[0],freeMargin=freeRad-total[1];
return {id:p.id,w:p.w,qCount:q.length,pairs:q.length*(q.length+1)/2,exactN:N.map(String),exactH:H.map(String),exactH2:HH.map(String),lambda:out(lambda),Erel1:out(E),Erel1squared:out(E2),varianceUpper:ceil(varI[1]),tangent:p.tangent,c0:out(c0),radialFirstPole:out(B0),m1SecondPole:out(B1),templeDen:floor(den),templeRelLower:temp===null?null:floor(temp),tripletTotalUpper:ceil(total[1]),tripletTotalLower:tlow===null?null:floor(tlow),ground15:[floor(groundL),ceil(groundU)],m0RadTotalLower:floor(m0RadTotal[0]),comPoleLower:floor(comPole),marginRadLower:floor(margRad),marginComLower:floor(margCom),freeM0RadPoleLower:floor(freeRad),freeRadMarginLower:floor(freeMargin),freeRadPass:freeMargin>=S/10000n,groundToM1VirialLower:floor(vr),gapUpper:ceil(gapU),gapLower:floor(gapL),passIdentity:pass,templePass:temp!==null&&tlow>groundU,pi:pi.map(String),cachedMoments:cache.size};
}

const fs=require('fs'),inputs=JSON.parse(fs.readFileSync(process.argv[2],'utf8'));console.log(JSON.stringify(inputs.map(verify),null,2));
