function literalControl(e){
 const mask=(1n<<18n)-1n,pc=n=>{let a=0;while(n){n&=n-1n;a++}return a},E=[];
 for(let t=0;t<2;t++)for(let[i,j]of e.edges)E.push([i+9*t,j+9*t,1]);for(let[i,j,s]of e.seams)E.push([i,j+9,s]);
 if(E.length!==30||E.filter(x=>x[2]===-1).length!==3||new Set(E.map(([i,j])=>[Math.min(i,j),Math.max(i,j)].join(','))).size!==30)throw Error('literal edge census');
 const index=n=>e.sectorIndex(Number(n&mask),Number(n>>18n)),add=(m,k,v)=>{let s=(m.get(k)||0)+v;if(s)m.set(k,s);else m.delete(k)};
 function col(n,flip=false){let m=new Map;for(let[i,j,t]of E){let a=Number(n>>BigInt(2*i)&3n),b=Number(n>>BigInt(2*j)&3n);if(a&&b&&a!==b){add(m,index(n),-2);add(m,index(n^(3n<<BigInt(2*i))^(3n<<BigInt(2*j))),2)}else if(!!a!==!!b){let src=a?i:j,dst=a?j:i,k=(a||b)===1?0:1,si=2*src+k,di=2*dst+k;let u=pc(n&((1n<<BigInt(si))-1n)),n2=n^(1n<<BigInt(si));u+=pc(n2&((1n<<BigInt(di))-1n));add(m,index(n2^(1n<<BigInt(di))),-8*(flip?1:t)*(u%2?-1:1));}}return m}
 const eq=(a,b)=>a.size===b.size&&[...a].every(([k,v])=>b.get(k)===v);
 let samples=new Set(e.blocks.flatMap(b=>[b.offset,b.offset+Math.floor(b.na*b.nb/2),b.offset+b.na*b.nb-1]));for(let i=0;i<400;i++)samples.add((i*7919+123457)%e.N);
 let ap=0;for(let i of samples){let [a,b]=e.decode(i),n=BigInt(a)|(BigInt(b)<<18n),x=col(n),y=e.column(a,b);if(!eq(x,y))throw Error('literal column '+i);if(!eq(x,col(n,true)))ap++}
 let v=e.Z(),expect=new Map;for(let B of e.blocks){let i=B.offset+Math.floor(B.na*B.nb/2),a=1+(B.k%11);v[i]=a;let [x,y]=e.decode(i);for(let [j,z]of col(BigInt(x)|(BigInt(y)<<18n)))add(expect,j,a*z)}
 let out=e.apply(v);let got=new Map;for(let i=0;i<out.length;i++)if(out[i])got.set(i,out[i]);if(!eq(expect,got)||!ap)throw Error('literal sparse superposition/AP control');return {samples:samples.size,apSensitive:ap,sparseColumns:e.blocks.length,nonzeroSparse:got.size,fullDimension:e.N};}
module.exports=literalControl;
