function alternate(plan, original, prior, upper){
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t}return a};
const rat=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]};
const parse=x=>{x=String(x);if(x.includes("/"))return rat(...x.split("/"));let neg=x.startsWith("-");if(neg)x=x.slice(1);let [a,b=""]=x.split(".");return rat((neg?-1n:1n)*BigInt(a+b),10n**BigInt(b.length))};
const plus=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),minus=(a,b)=>rat(a[0]*b[1]-b[0]*a[1],a[1]*b[1]),times=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),div=(a,b)=>rat(a[0]*b[1],a[1]*b[0]), cmp=(a,b)=>{let x=a[0]*b[1]-b[0]*a[1];return x>0n?1:x<0n?-1:0},str=a=>a.join("/");
const floor=(a,b)=>{let z=a/b;return a<0n&&a%b?z-1n:z},ceil=(a,b)=>-floor(-a,b),z=rat(0),one=rat(1);
const decimal=(a,upper=false)=>{let i=(upper?ceil:floor)(a[0]*10n**12n,a[1]),s=(i<0n?-i:i).toString().padStart(13,"0");return (i<0n?"-":"")+s.slice(0,-12)+"."+s.slice(-12)};
const record=a=>({exact:str(a),lower:decimal(a),upper:decimal(a,true)}), assert=(b,msg)=>{if(!b)throw Error(msg)},same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
function series(d,n){let v=z;for(let j=0;j<n;j++)v=plus(v,rat(j%2?-1n:1n,BigInt(2*j+1)*BigInt(d)**BigInt(2*j+1)));return v}
let piLo=minus(times(rat(16),series(5,24)),times(rat(4),series(239,25))),piHi=minus(times(rat(16),series(5,25)),times(rat(4),series(239,24)));assert(cmp(piLo,parse("3.14159"))>0&&cmp(piHi,parse("3.14160"))<0,"Machin pi");
let pi=parse("3.14160"),y=rat(177,200),rt=rat(2449,1000);
assert(cmp(times(rt,rt),rat(6))<0,"sqrt6");
// Far from exact three unchanged x=1 and one x=y; near from exact pair squared sum.
let far=plus(rat(9),plus(times(rat(-3),plus(rat(3),y)),plus(rat(3,2),div(times(rat(3),y),plus(one,y)))));
let near=minus(times(times(rat(3,2),rt),y),rat(3));assert(cmp(far,rat(1,4))>0&&cmp(near,rat(1,4))>0,"angular");
assert(same(record(far),original.far)&&same(record(near),original.near),"angular exact author");
// Increment identity h(x+d,y)-h(x,y) <= d, with h(0,0)=0. Rational test covers axes too.
let monotone=0, h=(x,y)=>cmp(plus(x,y),z)===0?z:div(times(x,y),plus(x,y));
for(let x=0;x<=10;x++)for(let j=x;j<=10;j++)for(let y0=0;y0<=10;y0++){let a=rat(x,10),b=rat(j,10),c=rat(y0,10),incr=minus(h(b,c),h(a,c));assert(cmp(incr,z)>=0&&cmp(incr,minus(b,a))<=0,"coordinate increment");monotone++}
let rows=[],oldChecks=0,counts={triangleWins:0,angularWins:0,angularIncrement:0,rescue:0,oldGridWins:0,oldGridRescues:0,noProfile:0,zeros:0,positive:0}; 
assert(plan.inputs.length===3&&plan.outerFractions.length===10&&plan.methods.length===4,"grid");
for(let [i,p] of plan.inputs.entries()){
 let R=parse(p.R),L=parse(p.L),U=parse(p.U);
 let match=upper.rows.filter(q=>cmp(parse(q.R),R)===0);assert(match.length>0,"upper source geometry");let best=match.reduce((a,b)=>BigInt(a.U)<BigInt(b.U)?a:b);assert(cmp(U,rat(BigInt(best.U),10n**12n))===0,"upper exact");
 for(let f of plan.outerFractions){
  let r1=times(R,parse(f)),res=[],orig=original.rows[rows.length];assert(orig.id===p.id&&orig.f===f&&same(record(r1),orig.r1),"r1");
  for(let [j,m] of plan.methods.entries()){
   let A=plus(parse(m.atomic),div(rat(3),R)),b=parse(m.b),gap=minus(A,L);assert(cmp(gap,z)>0,"positive gap");
   // Direct denominator clearing: smallest hundredth r0 such that gap*r0 >= b.
   let r0=rat(ceil(100n*b[0]*gap[1],b[1]*gap[0]),100n);assert(cmp(times(gap,r0),b)>=0&&cmp(times(gap,minus(r0,rat(1,100))),b)<0,"grid minimality");
   let outer=minus(A,div(b,r1)),P=z,item={label:m.label,r0:str(r0),outer:record(outer)};
   if(cmp(r1,r0)<=0){item.P=record(z);item.status="no profile";counts.noProfile++}
   else {let w=minus(r1,r0);let I=div(times(pi,pi),times(rat(8),times(w,w)));let den=minus(outer,L);assert(cmp(den,z)>0,"den");let raw=div(minus(outer,U),plus(den,I));P=cmp(raw,z)>0?raw:z;assert(cmp(P,one)<=0,"probability");item.I=record(I);item.P=record(P);item.raw=record(raw)}
   let expected=orig.results[j];assert(same(item,expected),"field mismatch "+p.id+" "+f+" "+m.label);
   if(j<2){let priorRow=prior[i].data[j].results.find(x=>x.fraction===f);if(priorRow){assert(priorRow.P.exact===str(P)&&priorRow.r0===str(r0),"old comparator");oldChecks++}}
   res.push(item)
  }
  let p0=parse(res[0].P.exact),pt=parse(res[2].P.exact),pa=parse(res[3].P.exact);
  let flags={triangleWins:cmp(pt,p0)>0,angularWins:cmp(pa,p0)>0,angularIncrement:cmp(pa,pt)>0,rescue:cmp(p0,z)===0&&cmp(pa,z)>0};
  for(let k in flags){assert(flags[k]===orig[k],"classification");counts[k]+=Number(flags[k])}
  if(prior[i].data[0].results.some(x=>x.fraction===f)){counts.oldGridWins+=Number(flags.angularWins);counts.oldGridRescues+=Number(flags.rescue)}
  counts[cmp(pa,z)>0?"positive":"zeros"]++;
  rows.push({id:p.id,f,r1:record(r1),results:res,...flags});
 }
}
assert(oldChecks===42&&rows.length===30,"comparison count");
return {far:record(far),near:record(near),rows,oldChecks,monotone,pi:{lo:str(piLo),hi:str(piHi)},counts};
}