function peer(A) {
const scale=10n**100n,fl=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),ce=(n,d)=>-fl(-n,d);
const rat=(n,d=1n)=>[fl(BigInt(n)*scale,BigInt(d)),ce(BigInt(n)*scale,BigInt(d))],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>{let x=a.flatMap(i=>b.map(j=>i*j)).sort((a,b)=>a<b?-1:a>b?1:0);return[fl(x[0],scale),ce(x[3],scale)]},div=(a,b)=>{if(b[0]<=0n)throw Error('denom');let x=a.flatMap(i=>b.map(j=>[fl(i*scale,j),ce(i*scale,j)]));return[x.reduce((m,z)=>m<z[0]?m:z[0],x[0][0]),x.reduce((m,z)=>m>z[1]?m:z[1],x[0][1])]},sc=(a,n,d=1n)=>mul(a,rat(n,d)),sum=a=>a.reduce(add,rat(0)),pow=(a,n)=>{let z=rat(1);while(n--)z=mul(z,a);return z;},fac=n=>n<2?1n:BigInt(n)*fac(n-1);
function exp(n){let t=rat(1),s=t,l,h;for(let i=1;i<=200;i++){t=sc(t,-n,64*i);s=add(s,t);if(i===199)l=s[0];if(i===200)h=s[1];}let z=[l,h];for(let i=0;i<6;i++)z=mul(z,z);return z}
let e=exp(10),e20=exp(20);
function moment(k){let pol=sum(Array.from({length:k+3},(_,j)=>rat(10n**BigInt(j),fac(j))));return sc(sub(rat(1),mul(e,pol)),fac(k+2),2n**BigInt(k+1))}
let f=Array.from({length:11},()=>rat(0));f[0]=rat(1);f[1]=rat(1,4);f[9]=rat(-1,5n**9n);f[10]=rat(-1,4n*5n**9n);
const conv=(a,b)=>{let z=Array.from({length:a.length+b.length-1},()=>rat(0));for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]=add(z[i+j],mul(a[i],b[j]));return z},integr=(a,k)=>sum(a.map((x,i)=>mul(x,moment(i+k)))),fp=f.slice(1).map((x,i)=>sc(x,i+1)),ff=conv(f,f),dff=conv(f,fp),dfdf=conv(fp,fp);
let m=sc(integr(ff,2),1,3),u=sc(integr(f,2),1,3),v=sc(integr(ff,4),1,15),t=sc(sum([sc(integr(ff,0),3),sc(integr(dff,1),2),integr(dfdf,2)]),1,6);
function S(n,x){return sc(x,3+3*n+n*n,3)}function K(n,x){return sc(x,1+n)}
let ov=S(10,e),k=K(10,e),SS=mul(ov,ov),J=sub(rat(1,10),sc(e20,11,10)),Jdirect=sub(sub(J,sc(S(20,e20),1,8)),sc(K(20,e20),1,4)),W0=add(sub(Jdirect,sc(J,2)),rat(1,10));
let lam=rat(41,100),C=sc(pow(rat(45,4),2),164,100000),norm=add(rat(1),sc(mul(pow(lam,2),pow(m,2)),6,10n**6n)),direct=add(W0,sum([sc(mul(lam,pow(u,2)),-12,10n**6n),sc(mul(pow(lam,2),mul(m,t)),12,10n**6n),sc(mul(pow(lam,2),pow(v,2)),216,10n**11n)]));
let cap=sc(mul(ov,k),2),mixed=mul(C,add(cap,sc(SS,21,10))),lower=neg(add(cap,sc(mixed,2))),n=sub(direct,lower),zoff=mul(add(rat(1),sc(C,2)),SS),zlow=sub(norm,zoff),zup=add(norm,zoff),controlNum=add(W0,cap);
if(n[0]<=0n||zlow[0]<=0n||controlNum[0]<=0n)throw Error('sign');
let quotient=div(n,zlow),control=div(controlNum,sub(rat(1),SS)),tick=10n**85n,shift=ce(quotient[1],tick),shiftlo=fl(quotient[0],tick),ctl=ce(control[1],tick),ctllo=fl(control[0],tick),U=shift-10n**15n,prev=-999998443107000n,ground=-1000045900315000n;
let rows={m,u,v,t,exp10:e,S:ov,K:k,W0,C,norm,directShiftNumerator:direct,baseExchangeNegativeCap:cap,mixedExchangeAbsoluteCap:mixed,exchangeLower:lower,antisymShiftNumeratorUpper:n,antisymNormUpper:zup,antisymNormLower:zlow};
for(let [key,val]of Object.entries(rows)){let a=A[key].map(BigInt);if(val[0]<a[0]*10n**20n||val[1]>a[1]*10n**20n)throw Error('not nested '+key)}
if(String(shift)!==A.tripletShiftUpperFemtoHa||String(ctl)!==A.controlUpperShiftFemtoHa||String(U)!==A.tripletTotalUpperFemtoHa||String(U-ground)!==A.gapUpperFemtoHa)throw Error('ticks');
return JSON.parse(JSON.stringify({scale,rows,quotient,control,shift,shiftlo,ctl,ctllo,U,prev,ground,gain:prev-U,gap:U-ground,primary:U<=-1000001000000000n,fallback:U< -1000000000000000n,material:prev-U>=2000000000n},(_,x)=>typeof x==='bigint'?String(x):x))
}