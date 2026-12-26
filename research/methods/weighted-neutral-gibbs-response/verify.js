'use strict';
const {old,newrows}=JSON.parse(require('fs').readFileSync(0,'utf8'));
const G=(a,b)=>{while(b){[a,b]=[b,a%b]}return a<0n?-a:a},F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=G(a,b);return[a/g,b/g]},cmp=(a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0,times=(a,b)=>F(a[0]*b[0],a[1]*b[1]),over=(a,b)=>F(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>F(a[0]**BigInt(n),a[1]**BigInt(n)),str=a=>a.map(String),ceil=a=>F((a[0]+a[1]-1n)/a[1]),min=(a,b)=>cmp(a,b)<=0?a:b;
const ns=newrows.filter(x=>x.C).map(x=>({t:F(...x.T),C:ceil(F(...x.C))})),os=old.filter(x=>x.C).map(x=>({t:F(...x.T),C:F(...x.C)}));
const cutoff=F(599,100);if(cmp(F(...old[0].A),F(1))<=0||cmp(F(...old[0].T),cutoff)!==0)throw Error('old cutoff');
const cap=(T,d,a)=>times(a.C,pow(over(a.t,T),d));
const rows=[],asym=[];
for(let v of ns){if(cmp(v.t,cutoff)>=0)continue;let d=1;while(cmp(times(v.C,pow(over(v.t,cutoff),d)),F(1))>=0)d++;if(cmp(times(v.C,pow(over(v.t,cutoff),d-1)),F(1))<0)throw Error('prior distance');asym.push({Teff:str(v.t),Cceil:str(v.C),firstDominatesAllOld:d});}
for(let T of [F(8),F(10),F(12)])for(let d of [0,10,25,50,60,75,100,150,200,300,400,500,568,569,600,700]){
 let on=os.reduce((best,a)=>cmp(cap(T,d,a),cap(T,d,best))<0?a:best),nn=ns.reduce((best,a)=>cmp(cap(T,d,a),cap(T,d,best))<0?a:best);
 let C0=cap(T,d,on),C1=cap(T,d,nn),globalOld=pow(over(cutoff,T),d);
 let charge0=min(C0,F(21,25)),charge1=min(min(C0,C1),F(21,25)),spin0=min(C0,F(3,5)),spin1=min(min(C0,C1),F(3,5));
 rows.push({T:str(T),d,oldTeff:str(on.t),newTeff:str(nn.t),oldCharge:str(charge0),newCharge:str(charge1),oldSpin:str(spin0),newSpin:str(spin1),strictCharge:cmp(charge1,charge0)<0,strictSpin:cmp(spin1,spin0)<0,allOldDominance:cmp(C1,globalOld)<0});
}
console.log(JSON.stringify({asym,rows}));
