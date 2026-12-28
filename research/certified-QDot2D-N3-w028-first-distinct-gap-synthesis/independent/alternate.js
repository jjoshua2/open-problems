function alternate(x){
const T=1000000000000000n,to=s=>BigInt(s.replace(".",""))*10n**BigInt(15-(s.split(".")[1]||"").length),sort=(a,b)=>a[1]<b[1]?-1:a[1]>b[1]?1:0,fmt=n=>String(n/T)+"."+String(n%T).padStart(15,"0");
let floors=x.floors.map(r=>[r.id,to(r.value)]).sort(sort),trials=x.trials.map(r=>[r.id,to(r.value)]).sort(sort),L=to(x.ground.L),U=to(x.ground.U),e0=floors[0][1],e1=trials[0][1],old=trials.find(r=>r[0]==="quartet")[1],spin=to(x.spinQuartetFloor);return{energy:[fmt(e0),fmt(e1)],gap:[fmt(e0-U),fmt(e1-L)],oldUpper:fmt(old-L),gain:fmt(old-e1),gainFraction10000:String((old-e1)*10000n/(old-L)),excluded:floors.filter(r=>r[1]>e1).map(r=>[r[0],fmt(r[1]-e1)]),unresolved:floors.filter(r=>r[1]<=e1).map(r=>[r[0],fmt(e1-r[1])]),spinUnresolved:spin<=e1,spinSlack:fmt(e1-spin)};
}

if(typeof require==='function'){let fs=require('fs');console.log(JSON.stringify(alternate(JSON.parse(fs.readFileSync(process.argv[2],'utf8'))),null,2))}
