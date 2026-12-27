
function v1FourierCoverage(w){
 const pack=a=>a.reduce((z,i)=>z|(1n<<BigInt(i)),0n),pos=(x,y)=>((x%8)+8)%8+8*(((y%8)+8)%8),type=(a,b)=>{let x=Math.abs(a%8-b%8),y=Math.abs((a>>3)-(b>>3));x=Math.min(x,8-x);y=Math.min(y,8-y);return [Math.min(x,y),Math.max(x,y)].join(",")},put=(m,k,v)=>m.set(k,(m.get(k)||0n)+BigInt(v)),g=new Map;
 for(let o=0;o<2;o++)for(let y=0;y<8;y++)for(let x=0;x<8;x++){let map=i=>o?pos(x+(i>>2),y+i%4):pos(x+i%4,y+(i>>2));if(new Set(Array.from({length:16},(_,i)=>map(i))).size!==16)throw Error("geometry");for(let [k,h,z,c]of w.coeff){if(!["K","Z"].includes(k)||new Set([...h,...z]).size!==h.length+z.length||z.length%2)throw Error("terms");put(g,k+":"+pack(h.map(map))+":"+pack(z.map(map)),c)}}
 let groups={},edges={};for(let a=0;a<64;a++)for(let b=a+1;b<64;b++){let t=type(a,b),key="K:"+pack([a,b])+":0";if(["0,1","0,3","1,2","2,3"].includes(t)){let v=g.get(key);if(v===undefined)throw Error("missing type");if(groups[t]!==undefined&&groups[t]!==v)throw Error("nonuniform");groups[t]=v;edges[t]=(edges[t]||0)+1}}
 let target=new Map;for(let a=0;a<64;a++)for(let b=a+1;b<64;b++){let t=type(a,b),p=pack([a,b]);if(groups[t]!==undefined)target.set("K:"+p+":0",groups[t]);if(t==="0,1")target.set("Z:0:"+p,BigInt(w.Q*w.V*w.q))}
 for(let [k,v]of g)if(v!==(target.get(k)||0n))throw Error("coverage "+k);for(let [k,v]of target)if(g.get(k)!==v)throw Error("target");let scale=BigInt(4*w.q*w.Q),rr=Object.fromEntries(Object.entries(groups).map(([k,v])=>[k,(k==="0,1"?scale:0n)-v]));
 // Build displacement kernel from literal neighbors of origin and all 64 momenta.
 let shifts=[];for(let j=1;j<64;j++){let t=type(0,j);if(rr[t]!==undefined)shifts.push({x:j%8,y:j>>3,c:rr[t]})}
 const S=1000000000000000n,lo=1414213562373095n,hi=1414213562373096n;if(!(lo*lo<2n*S*S&&hi*hi>2n*S*S))throw Error("sqrt");
 // Twice cos via x^8=1 real recurrence table (integer rational/sqrt2 coefficients).
 let cos=[[2n,0n],[0n,1n],[0n,0n],[0n,-1n],[-2n,0n],[0n,-1n],[0n,0n],[0n,1n]],bands=[];
 for(let kx=0;kx<8;kx++)for(let ky=0;ky<8;ky++){let a=0n,b=0n;for(let {x,y,c}of shifts){let [u,v]=cos[(kx*x+ky*y)%8];a-=c*u;b-=c*v}let lower=a*S+b*(b>=0n?lo:hi);bands.push({kx,ky,a:String(a),b:String(b),lo:String(lower)})}
 bands.sort((a,b)=>BigInt(a.lo)<BigInt(b.lo)?-1:BigInt(a.lo)>BigInt(b.lo)?1:0);let sum=bands.slice(0,32).reduce((s,x)=>s+BigInt(x.lo),0n),den=2n*scale*S*64n,gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,d=gcd(sum,den);
 let B=Math.min(...w.B),rank=[];for(let n=0;n<=20;n++){let v=Infinity;for(let h=0;h<=4;h++)for(let t=0;t<=4;t++){if(n-h-t<0||n-h-t>12)continue;v=Math.min(v,w.B[Math.min(n-h,16-(n-h))]+w.B[Math.min(n-t,16-(n-t))])}rank.push(v-2*B)}
 return{keys:g.size,nonzero:[...g.values()].filter(v=>v!==0n).length,edges,coeff:Object.fromEntries(Object.entries(groups).map(([k,v])=>[k,String(v)])),scale:String(scale),shifts:shifts.length,bands,residual:[String(sum/d),String(den/d)],rank,outerMin:Math.min(...rank.filter((v,n)=>n<=7||n>=13))}
}
