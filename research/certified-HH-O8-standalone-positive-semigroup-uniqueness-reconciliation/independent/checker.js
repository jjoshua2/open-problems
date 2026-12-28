function independent(){
let pop=x=>{let n=0;for(;x;x&=x-1)n++;return n},m=Array.from({length:256},(_,i)=>i).filter(i=>pop(i)===4),sg=(x,k)=>pop(x&((1<<k)-1))&1?-1:1,move=(x,a,b)=>{if(!(x>>a&1)||(x>>b&1))return null;let y=x^(1<<a);return{x:y|(1<<b),h:-sg(x,a)*sg(y,b)}};
let counts={openMinus:0,openPlus:0,wrapMinus:0,wrapPlus:0},hist=Array(33).fill(0),oneHist=Array(17).fill(0),maxDegree=0,dist=x=>Array.from({length:8},(_,i)=>i).reduce((s,j)=>s+((x>>j)&1)*j,0)-6;
for(let u of m){oneHist[dist(u)]++;for(let d of m){let x=u|(d<<8),degree=0;hist[dist(u)+dist(d)]++;for(let s of [0,8])for(let a=0;a<8;a++)for(let b of [(a+1)%8,(a+7)%8]){let y=move(x,s+a,s+b);if(!y)continue;if(pop(y.x&255)!==4||pop(y.x>>8)!==4)throw Error('closure');let back=move(y.x,s+b,s+a);if(back.x!==x||back.h!==y.h)throw Error('Hermitian');let k=(Math.abs(a-b)===7?'wrap':'open')+(y.h===-1?'Minus':'Plus');counts[k]++;if(Math.abs(a-b)!==7)degree++}maxDegree=Math.max(degree,maxDegree)}}
let conv=Array(33).fill(0);for(let i=0;i<17;i++)for(let j=0;j<17;j++)conv[i+j]+=oneHist[i]*oneHist[j];if(conv.some((x,i)=>x!==hist[i]))throw Error();
let x=15|(15<<8),cycle=[],prod=1;for(let [a,b]of [[0,7],[1,0],[2,1],[3,2],[7,6],[6,5],[5,4],[4,3]]){let y=move(x,a,b);if(!y)throw Error('cycle');cycle.push([a,b,y.h]);prod*=y.h;x=y.x}if(x!==(15|(15<<8))||prod!==-1)throw Error();
let occupancy=[];for(let u of m)for(let d of m){let D=pop(u&d),sum=Array.from({length:8},(_,i)=>((u>>i&1)+(d>>i&1))**2).reduce((a,b)=>a+b,0);if(sum!==8+2*D)throw Error('square');occupancy[D]=(occupancy[D]||0)+1;}
return {states:m.length**2,oneSpin:m.length,counts,maxDegree,oneHist,hist,cycle,prod,occupancy,scalarMin:-8}
}

console.log(JSON.stringify(independent(),null,2));