function audit(a){
const S=10n**135n,T=10n**15n,check=(q,m)=>{if(!q)throw Error(m)},f=(n,d)=>n/d-(n<0n&&n%d?1n:0n),c=(n,d)=>-f(-n,d);
function lowerRoot(n){let lo=0n,hi=1n<<BigInt((n.toString(2).length+1)>>1);while(hi-lo>1n){let m=(lo+hi)>>1n;if(m*m<=n)lo=m;else hi=m;}return lo}
function upperRoot(n){let l=lowerRoot(n);return l*l===n?l:l+1n}
let lambda=[lowerRoot(72n*S*S),upperRoot(72n*S*S)];
check(lambda[0]**2n<72n*S*S&&lambda[1]**2n>72n*S*S,'root');
let ct=[f(32n*S-lambda[1],128n),c(32n*S-lambda[0],128n)],off=[f(3n*lambda[0],8n),c(3n*lambda[1],8n)];
check(ct[0]>0n,'positive oscillator');let sqrtc=[lowerRoot(ct[0]*S),upperRoot(ct[1]*S)],pole=[10n*sqrtc[0]+off[0],10n*sqrtc[1]+off[1]],phys=[f(S+pole[0],4n),c(S+pole[1],4n)];
let str=x=>x.map(String),ticks=x=>[String(f(x[0]*T,S)),String(c(x[1]*T,S))];
for(let [k,v] of [['lambda',lambda],['c',ct],['offset',off],['pole',pole],['physical',phys]])check(JSON.stringify(str(v))===JSON.stringify(a[k]),k);
let pt=ticks(phys);check(JSON.stringify(pt)===JSON.stringify(a.physicalTicks),'pole tick');
let U=2038908092529639n,g=1000000000000n,floors=[BigInt(pt[0]),2175578675877888n,2213852790000000n,2055323685391411n,2067471109100218n,2049967372629512n,2175578675877888n,2073016349574035n];check(floors.every((v,i)=>String(v)===a.floors[i].L&&String(v-U)===a.floors[i].gap&&v>=U+g),'floors');
let min=floors.reduce((x,y)=>x<y?x:y),sign=floors.slice(0,3).reduce((x,y)=>x<y?x:y),bare=3n*T/2n;
check(String(min-U)===a.margin&&String(min)===a.minFull[1]&&String(sign)===a.minSign[1]&&bare<U+g&&a.bareTicks.every(v=>BigInt(v)===bare),'gate');
return {scale:String(S),lambda:str(lambda),c:str(ct),offset:str(off),sqrtC:str(sqrtc),pole:str(pole),physical:str(phys),physicalTicks:pt,floors:floors.map(String),minSign:String(sign),minFull:String(min),gap:String(min-U),bare:String(bare),groundDimensionFixedM:2,groundDimensionFull:4};
}
if(typeof require==='function'&&require.main===module){console.log(JSON.stringify(audit(JSON.parse(require('fs').readFileSync(process.argv[2],'utf8'))),null,2));}
