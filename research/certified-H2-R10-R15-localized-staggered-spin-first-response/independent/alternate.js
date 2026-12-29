function audit(){
const T=10n**15n,checks=(x,m)=>{if(!x)throw Error(m)},ceil=(n,d)=>(n+d-1n)/d;
let rows=[];
for(let [R,pn,pd,b,pole,gap] of [[10,96941547n,125000000n,3n,191339013640n,47457208n],[15,486537717n,500000000n,9n,197380610247n,82616814n]]){
let a=R===10?BigInt(R)/2n-b:(BigInt(R)-b)/2n,d=4n*a*a;checks(a===(R===10?2n:3n),'slab');
let gapD=R===10?10n**12n:10n**15n,poleD=10n**12n;
let p=pn*T/pd;checks(p*pd===pn*T,'exact p');
let m1=ceil((pd-pn)*T,pd*d),global=ceil(T,d);
// single rational lower bound in each case, no intermediate loss rounding
let den=pd*d*pole,num=pn*d*pole-(pd-pn)*poleD,numG=pn*d*pole-pd*poleD;
checks(num>0n&&numG>0n,'weight');let w=num*T/den,wG=numG*T/den;
let chi=2n*w*gapD/gap,chiG=2n*wG*gapD/gap;
let pGate=(R===10?65n:95n)*T/100n,cGate=(R===10?10000n:10000000n)*T;
checks(w>=pGate&&chi>=cGate&&wG<pGate&&chiG>=cGate,'controls');
rows.push({R,a,p,pole:pole*T/poleD,gap:gap*T/gapD,localFsumUpper:m1,globalFsumUpper:global,firstWeightLower:w,globalControlFirstWeightLower:wG,firstWeightGain:w-wG,chiLower:chi,globalControlChiLower:chiG,chiGain:chi-chiG,weightPass:w>=pGate,chiPass:chi>=cGate,uniformWeight:0n,uniformChi:0n})}
return JSON.parse(JSON.stringify({scale:T,rows},(_,x)=>typeof x==='bigint'?String(x):x))}
if(typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(audit(),null,2));