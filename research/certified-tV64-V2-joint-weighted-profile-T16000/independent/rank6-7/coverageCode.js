function independentCoverage(w){
 const pack=a=>a.reduce((z,i)=>z|(1n<<BigInt(i)),0n),tar=new Map,got=new Map;
 const put=(m,key,val)=>m.set(key,(m.get(key)||0n)+BigInt(val)),pos=(x,y)=>(x%8)+8*(y%8);
 for(let i=0;i<64;i++){let x=i%8,y=i>>3;for(let j of [pos(x+1,y),pos(x,y+1)]){let p=pack([i,j]);put(tar,"K:"+p+":0",4*w.Q*w.alpha);put(tar,"Z:0:"+p,w.Q*w.V*w.q)}}
 for(let phase=0;phase<2;phase++)for(let o=0;o<2;o++)for(let i=0;i<64;i++){let x=i%8,y=i>>3;const map=j=>o?pos(x+(j>>2)+phase,y+j%4):pos(x+j%4,y+(j>>2)+phase);
 if(new Set(Array.from({length:16},(_,j)=>map(j))).size!==16)throw Error("geometry");
 for(let [k,h,z,c]of w.coeff)put(got,k+":"+pack(h.map(map))+":"+pack(z.map(map)),c)}
 for(let [k,c]of got)if(c!==2n*(tar.get(k)||0n))throw Error("coverage "+k);
 for(let [k,c]of tar)if(got.get(k)!==2n*c)throw Error("missing");
 let out=[];for(let n=0;n<=20;n++){let best=Infinity;for(let a=0;a<=4;a++)for(let b=0;b<=4;b++){let c=n-a-b;if(c<0||c>12)continue;let l=w.B[Math.min(a+c,16-a-c)]+w.B[Math.min(b+c,16-b-c)];best=Math.min(best,l)}out.push(best-2*Math.min(...w.B))}
 return {gotKeys:got.size,targetKeys:tar.size,translations:256,terms:w.coeff.length,rankReserve:out,outerMin:Math.min(...out.filter((v,i)=>i<=6||i>=14))}
}