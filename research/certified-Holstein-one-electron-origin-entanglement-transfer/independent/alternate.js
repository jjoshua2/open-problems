function verify(p,donor,strong,author,six,src,raw){
const S=1000000n,T=1000000000000n;
const assert=(x,m)=>{if(!x)throw Error(m)};
const frac=s=>s.split('/').map(BigInt);
let rows=[];
for(let i=0;i<8;i++){
let a=author[i], v=JSON.parse(raw[i].content), N=BigInt(v.n_sites);
assert(raw[i].sha===src.sources[i].sha&&v.instance_id===a.instance&&v.n_sites===a.N&&v.params.N===1&&v.params.spinless&&v.params.t===1&&v.boundary==='P'&&v.params.w===(i<4?1:.5)&&v.params.g===a.g,'source '+i);
let lo,hi,gapN,gapD;
if(i<6){let z=p.scalarRows[i];[lo,hi]=z.interval6[1].map(BigInt);gapN=BigInt(z.gap9);gapD=1000000000n;
assert(p.moments[i].events[1][1]==='origin'&&z.at.ok&&!z.next.ok,'six scope');
let [n,d]=frac(six[i].prob[1][0]),[m,e]=frac(six[i].prob[1][1]),[b,c]=frac(six[i].gap);
assert(n*S===lo*d&&m*S===hi*e&&b*gapD===gapN*c&&six[i].positive.yes&&!six[i].next.yes,'six dual');
}else if(i===6){let z=donor.scalar.intervals[1];lo=BigInt(z.lower6);hi=BigInt(z.upper6);[gapN,gapD]=frac(donor.scalar.shift);
assert(z.name==='one_at_electron'&&JSON.stringify(donor.norm.positions[1])==='[[0,1]]','donor event');assert(frac(donor.scalar.detShift)[0]>0n&&frac(donor.scalar.negativeDetShift)[0]<0n,'donor gap');}
else{[lo,hi]=strong.projectorTicks6[1].map(BigInt);gapN=BigInt(strong.gapTicks9);gapD=1000000000n;assert(strong.events[1].name==='origin'&&strong.positive.yes&&!strong.next.yes,'strong event');}
assert(lo*N>S&&hi<=S&&gapN>0n,'positive');
let X=N*lo-S,dist=X*T/(N*S),neg=X*T/(2n*S),rank=(N*lo+S-1n)/S;
let old=[null,null,null,null,3246474182n,1305851914n,576202210n,null][i],gain=old===null?null:dist-old;
let eq=(r,n,d)=>BigInt(r[0])*d===BigInt(r[1])*n;
assert(eq(a.p,lo,S)&&eq(a.gap,gapN,gapD)&&eq(a.productCap,1n,N)&&eq(a.traceLower,X,N*S)&&eq(a.negativityLower,X,2n*S)&&eq(a.Np,N*lo,S),'rat '+i);
assert(BigInt(a.traceLowerTicks12)===dist&&BigInt(a.negativityTicks12)===neg&&BigInt(a.SchmidtRankLower)===rank,'ticks '+i);
if(old!==null){assert(eq(a.oldTaper,old,T)&&eq(a.improvement,X*T-old*N*S,N*S*T)&&BigInt(a.improvementTicks12)===gain&&gain>=T/100n&&a.materialGate===true,'gain');}
if(i===7)assert(dist>=T/100n&&a.materialGate===true,'strong gate');
assert(a.localizedProduct.originEvent==='1'&&eq(a.localizedProduct.rankOneProjector,1n,N)&&a.localizedProduct.separableTraceToSelf==='0','control');
rows.push({instance:a.instance,source:raw[i].sha,p6:String(lo),pUpper6:String(hi),gap:[String(gapN),String(gapD)],trace12:String(dist),negativity12:String(neg),rank:String(rank),gain12:gain===null?null:String(gain)});
}return rows;
}
// Node argv: six-peer donor-peer strong-peer author-rows six-author source-receipt source-read.json
if(typeof require==='function'&&require.main===module){const fs=require('fs');console.log(JSON.stringify(verify(...process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')))),null,2));}
