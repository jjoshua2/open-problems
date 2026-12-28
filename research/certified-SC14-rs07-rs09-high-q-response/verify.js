function calc(){
const D=10n**45n,F=10n**30n,T=10n**12n,fd=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),cd=(a,b)=>-fd(-a,b);
let pl=0n,pu=0n;for(let a of [2n,3n]){for(let j=0n;j<=100n;j++){let b=(2n*j+1n)*a**(2n*j+1n);if(j%2n===0n){pl+=D/b;pu+=cd(D,b);}else{pl-=cd(D,b);pu-=D/b;}}pl-=cd(D,203n*a**203n);}pl*=4n;pu*=4n;
const root=(a,k)=>{let l=0n,h=1n;while(h**k<=a)h*=2n;while(h-l>1n){let m=(h+l)/2n;if(m**k<=a)l=m;else h=m;}return l;};
const roots=(lo,hi,d)=>[root(lo/d,3n),root(cd(hi,d),3n)+1n],rows=[];
for(let [r,U,G] of [[7n,21216503409012n,200000000000n],[9n,10910705907407n,5000000000n]]){
const den=2n*14n**2n*r**6n*D,fac=9n*10n**6n,[kl,ku]=roots(fac*pl**4n,fac*pu**4n,den);
const donors=[];for(let [s,L] of [[10n,7302965528051n],[30n,-1589602000000n]]){let aL=fd((s-r)*kl,s),bL=fd(s*L,r),K=cd((U-bL)*D*F,aL*T),gap=k=>fd(BigInt(k)*aL*T,D)+bL-U;donors.push({s:String(s),L:String(L),aL:String(aL),bL:String(bL),K:String(K),g6:String(gap(14)),g8:String(gap(16))});}
let K=donors.map(x=>BigInt(x.K)).reduce((a,b)=>a<b?a:b),Kdonor=donors.find(x=>BigInt(x.K)===K).s;
for(let q of [6n,8n]){
let Q=q*q,delta=donors.map(x=>BigInt(x[q===6n?"g6":"g8"])).concat([G]).reduce((a,b)=>a>b?a:b),bounds=direction=>{let C=cd(4n*K,BigInt(direction)*Q),sqrt=root(C*(C+4n*F),2n)+1n,upper=cd(2n*F+C+sqrt,2n),lower=fd(F*F,upper),frac=fd(lower*lower,F),chiL=fd(2n*frac*D,ku*Q),chiU=cd(2n*upper*T,delta),global=cd(2n*upper*T,G);return {C:String(C),S:[String(lower),String(upper)],fraction:String(frac),chi:[String(chiL),String(chiU)],globalGapOnlyUpper:String(global)};};
let v=bounds(3),ctrl=bounds(1),l=BigInt(v.S[0]),c=BigInt(ctrl.S[0]),freeRatioNum=7n*(q*q-4n),freeRatioDen=7n*q*q-20n,actualFreeFraction=fd(BigInt(v.fraction)*freeRatioNum,freeRatioDen),axisDelta=donors.map(x=>BigInt(x.g8)).concat([G]).reduce((a,b)=>a>b?a:b),axisUpper=cd(2n*BigInt(v.S[1])*T,axisDelta);rows.push({r:String(r),q:String(q),K:String(K),Kdonor,kap:[String(kl),String(ku)],donors,delta:String(delta),priorGap:String(G),actualFreeFraction:String(actualFreeFraction),freeImpulseRatio:[String(freeRatioDen),String(freeRatioNum)],axisDelta:String(axisDelta),axisChiUpper:String(axisUpper),cubic:v,totalK:ctrl,triangleLower:v.S[0],Sgate:2n*l>=F,impulseGate:4n*BigInt(v.fraction)>=F,gain20pct:5n*l>=6n*c});
}
}return {D:String(D),F:String(F),T:String(T),pi:[String(pl),String(pu)],rows};
}
console.log(JSON.stringify(calc(),null,2));