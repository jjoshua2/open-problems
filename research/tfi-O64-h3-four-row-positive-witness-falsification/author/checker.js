function evaluate(source,params){
 const d=typeof source==="string"?JSON.parse(source):source,p=typeof params==="string"?JSON.parse(params):params;
 if(d.model!=="TFIsing"||d.lattice!=="square"||d.n_sites!==64||d.boundary!=="O"||d.params.h!==3||d.instance_id!=="TFIsing/square_64_O_3")throw Error("literal source");
 const prototypes=[[[0,0],[0,1]],[[0,0],[1,1]],[[0,0],[0,2]],[[0,0],[0,1],[1,0],[1,1]],[[0,0],[1,2]],[[0,1],[1,0],[1,2],[2,1]],[[0,0],[0,1],[0,2],[1,1]],[[0,0],[1,0],[2,0],[2,1]],[[0,0],[1,0],[1,1],[2,1]],[[0,0],[2,2]],[[0,0],[0,3]],[[0,0],[1,3]],[[0,0],[2,3]],[[0,0],[0,4]],[[0,0],[1,4]]];
 const terms=[],counts=[];
 for(let k=0;k<15;k++){
  let shapes=new Map,placed=new Map;
  for(let swap of (k<10?[false,true]:[false]))for(let a of [-1,1])for(let b of [-1,1]){
   let t=prototypes[k].map(([r,c])=>swap?[a*c,b*r]:[a*r,b*c]),rm=Math.min(...t.map(x=>x[0])),cm=Math.min(...t.map(x=>x[1]));t=t.map(([r,c])=>[r-rm,c-cm]).sort((x,y)=>x[0]-y[0]||x[1]-y[1]);shapes.set(JSON.stringify(t),t)
  }
  for(let shape of shapes.values()){let h=1+Math.max(...shape.map(x=>x[0])),w=1+Math.max(...shape.map(x=>x[1]));for(let r=0;r+h<=8;r++)for(let c=0;c+w<=8;c++){let e=shape.map(([u,v])=>8*(r+u)+c+v).sort((a,b)=>a-b);if(new Set(e).size!==e.length)throw Error("motif distinct sites");placed.set(e.join(","),e)}}
  counts.push(placed.size);for(let e of placed.values())terms.push({k,e})
 }
 if(counts.some((n,k)=>n!==p.counts[k]))throw Error("motif census "+counts);
 const bonds=terms.filter(t=>t.k===0).map(t=>t.e);if(bonds.length!==112||bonds.some(([i,j])=>Math.abs(i%8-j%8)+Math.abs((i>>3)-(j>>3))!==1))throw Error("physical edges");
 const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b){let t=a%b;a=b;b=t}return a||1n},Q=(a,b=1n)=>{if(b<=0n)throw Error('den');let g=gcd(a,b);return[a/g,b/g]},A=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),M=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),cmp=(x,y)=>x[0]*y[1]-y[0]*x[1],f=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),c=(a,b)=>-f(-a,b);
 const R=p.ratios.map(x=>Q(...x.map(BigInt))),L=Q(-2026799488n,10000000n),T=Q(-2026699488n,10000000n),names=["all-plus","checkerboard","vertical-midwall","horizontal-midwall"];
 let configs=names.map((_,k)=>Array.from({length:64},(_,i)=>k===0?1:k===1?((i%8+(i>>3))%2?-1:1):k===2?(i%8<=3?1:-1):(i>>3)<=3?1:-1)),rows=[];
 for(let s of configs){let sigma=terms.map(({e})=>e.reduce((z,i)=>z*s[i],1)),exponents=Array.from({length:64},()=>Array(15).fill(0));
  for(let [i,{k,e}]of terms.entries())for(let site of e)exponents[site][k]-=sigma[i];
  let ratios=exponents.map(ex=>ex.reduce((v,e,k)=>{let [a,b]=R[k];return M(v,e>=0?Q(a**BigInt(e),b**BigInt(e)):Q(b**BigInt(-e),a**BigInt(-e)))},Q(1n)));
  let diagonal=-bonds.reduce((z,[i,j])=>z+s[i]*s[j],0),energy=A(Q(BigInt(diagonal)),M(Q(-3n),ratios.reduce(A,Q(0n))));rows.push({name:names[rows.length],spins:s,diagonal,exponents,ratios:ratios.map(r=>r.map(String)),energy:energy.map(String),ticks12:[String(f(energy[0]*10n**12n,energy[1])),String(c(energy[0]*10n**12n,energy[1]))],materialObstruction:cmp(energy,T)<0n,anyImprovementObstruction:cmp(energy,L)<0n})
 }
 return {counts,bonds:bonds.length,motifs:terms.length,rows,materialObstruction:rows.some(x=>x.materialObstruction),anyImprovementObstruction:rows.some(x=>x.anyImprovementObstruction)};
}
