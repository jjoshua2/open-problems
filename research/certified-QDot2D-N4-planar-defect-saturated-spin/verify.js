// Exact replay. Units 10^-15, outward floor. No floating point proof arithmetic.
const D=10n**15n, U=3790348189942261n,L=3536256490000000n;
const prior=[11391699969600635n,12056471271209737n,12573434248204522n];
function tick(e0){ // x >= e0+delta/sqrt(2x), delta^2=(3/16)^2/(7/25)=225/1792
  let a=e0,b=e0+D;
  const ok=x=> 2n*x*(x-e0)**2n*1792n<=225n*D**3n;
  if(ok(b))throw Error("bracket");while(b-a>1n){let m=(a+b)/2n;if(ok(m))a=m;else b=m}
  if(!ok(a)||ok(a+1n))throw Error("tick");return a;
}
const fl=x=>7n*(D+x)/25n;
const base=prior.map(fl),refined=prior.map(tick),newFloor=refined.map(fl);
const com=L+7n*D/25n, highTotal=newFloor[2]<com?newFloor[2]:com;
const q4=[];const orb=[];for(let q=0;q<=4;q++)for(let m=-q;m<=q;m+=2)orb.push([q,m]);
for(let a=0;a<orb.length;a++)for(let b=a+1;b<orb.length;b++)for(let c=b+1;c<orb.length;c++)for(let d=c+1;d<orb.length;d++){let v=[orb[a],orb[b],orb[c],orb[d]],q=v.reduce((p,x)=>p+x[0],0);if(q<=4)q4.push({q,L:v.reduce((p,x)=>p+x[1],0),v})}
if(q4.length!==3||q4.some(v=>v.q!==4)||q4.map(v=>v.L).sort((a,b)=>a-b).join()!= "-2,0,2")throw Error("census");
const out={base,refined,newFloor,com,highTotal,primary:newFloor[1]>U,primaryMiss:U-newFloor[1],gain:newFloor[1]-base[1],secondary:newFloor[1]-base[1]>=D/50n,conditionalS2L:[-2,0,2],forbiddenS2Floor:newFloor[2],forbiddenS2Margin:newFloor[2]-U,oldHighL:base[2],newHighLGain:highTotal-base[2],q4};
console.log(JSON.stringify(out,(k,v)=>typeof v==="bigint"?v.toString():v,2));