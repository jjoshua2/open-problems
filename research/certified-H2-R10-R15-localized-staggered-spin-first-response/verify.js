function run(){
const T=10n**15n,F=(a,b)=>a/b,C=(a,b)=>(a+b-1n)/b,rows=[];
for(let [R,p,a,pole,gap] of [[10,775532376000000n,2n,191339013640000n,47457208000n],[15,973075434000000n,3n,197380610247000n,82616814n]]){
 // all p,pole,gap represented on 10^15 scale; a integer bohr.
 let den=4n*a*a,local=C(T-p,den),global=C(T,den);
 // direct rational cancellation; use upper deficit bound rounded on scale T.
 let loss=C((T-p)*T,den*pole),lossGlobal=C(T*T,den*pole),w=p-loss,wG=p-lossGlobal;
 let chi=F(2n*w*T,gap),chiG=F(2n*wG*T,gap);
 let pGate=R===10?650000000000000n:950000000000000n,cGate=R===10?10000n*T:10000000n*T;
 if(w<pGate||chi<cGate)throw Error('primary');
 rows.push({R,a,p,pole,gap,localFsumUpper:local,globalFsumUpper:global,firstWeightLower:w,globalControlFirstWeightLower:wG,firstWeightGain:w-wG,chiLower:chi,globalControlChiLower:chiG,chiGain:chi-chiG,weightPass:w>=pGate,chiPass:chi>=cGate,uniformWeight:0n,uniformChi:0n});
}
return JSON.parse(JSON.stringify({scale:T,rows},(_,v)=>typeof v==='bigint'?String(v):v))
}
if(typeof module!=='undefined'&&require.main===module)console.log(JSON.stringify(run(),null,2))
