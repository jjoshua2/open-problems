function directFourier(prior){
let occ=Array.from({length:65536},(_,w)=>{let a=[],x=w;while(x){let bit=x&-x;a.push(31-Math.clz32(bit));x^=bit}return a}),W=Array.from({length:65536},(_,w)=>w).filter(w=>occ[w].length===5),mom=w=>{let x=0,y=0;for(let k of occ[w]){x+=(k&3);y+=k>>2}return(x&3)+4*(y&3)},P=W.filter(w=>mom(w)===0),out=W.map(()=>[0n,0n]),ix=new Map(W.map((w,i)=>[w,i])),count=0,terms=0,ph=(p,x)=>((p&3)*(x&3)+(p>>2)*(x>>2))&3;
if(P.length!==273||prior.qGround.length!==273)throw Error("basis");
for(let k=0;k<P.length;k++){let a=prior.qGround[k];if(!a)continue;let v=new Map([[0,[1,0]]]);
for(let p of occ[P[k]]){let u=new Map;for(let [w,c] of v){if(!c[0]&&!c[1])continue;for(let x=0;x<16;x++){if(w>>x&1)continue;let sign=occ[w].filter(j=>j>x).length%2?-1:1,b=ph(p,x),re=b===0?c[0]:b===1?-c[1]:b===2?-c[0]:c[1],im=b===0?c[1]:b===1?c[0]:b===2?-c[1]:-c[0],j=w|1<<x,d=u.get(j)??[0,0];d[0]+=sign*re;d[1]+=sign*im;u.set(j,d);terms++}}v=u}
for(let [w,c] of v){let j=ix.get(w);out[j][0]+=BigInt(a)*BigInt(c[0]);out[j][1]+=BigInt(a)*BigInt(c[1]);count++}}
return{q:out.map(x=>x.map(String)),count,terms,W};
}
return directFourier;