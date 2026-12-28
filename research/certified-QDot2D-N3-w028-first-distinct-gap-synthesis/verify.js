
function synthesize(input){
const T=10n**15n,parse=s=>{let [a,b='']=s.split('.');if(b.length>15)throw Error('precision');return BigInt(a)*T+BigInt(b.padEnd(15,'0'))},fmt=x=>{let sign=x<0n?'-':'';if(x<0n)x=-x;return sign+String(x/T)+'.'+String(x%T).padStart(15,'0')};
if(input.ground.fixedDimension!==2||input.ground.fullDimension!==4)throw Error('ground dimensions');
let L=parse(input.ground.L),U=parse(input.ground.U),floors=input.floors.map(x=>({...x,n:parse(x.value)})),upper=input.trials.map(x=>({...x,n:parse(x.value)}));
let fl=floors.reduce((a,b)=>a.n<b.n?a:b),up=upper.reduce((a,b)=>a.n<b.n?a:b),old=upper.find(x=>x.id==='quartet');
if(fl.n<=U||up.n<fl.n)throw Error('first spectral interval');
let s3=parse(input.spinQuartetFloor);
return{energyInterval:[fmt(fl.n),fmt(up.n)],gapInterval:[fmt(fl.n-U),fmt(up.n-L)],lowerSector:fl.id,upperTrial:up.id,priorGapUpper:fmt(old.n-L),upperGain:fmt(old.n-up.n),angularExcluded:floors.filter(x=>x.n>up.n).map(x=>({id:x.id,margin:fmt(x.n-up.n)})),angularUnresolved:floors.filter(x=>x.n<=up.n).map(x=>({id:x.id,slack:fmt(up.n-x.n)})),quartetExcluded:s3>up.n,quartetFloorBelowUpper:fmt(up.n-s3)}
}

if(typeof require==='function'){let fs=require('fs'),x=JSON.parse(fs.readFileSync(process.argv[2],'utf8'));console.log(JSON.stringify(synthesize(x),null,2))}
