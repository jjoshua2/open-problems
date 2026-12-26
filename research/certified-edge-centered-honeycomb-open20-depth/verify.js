function makeGraph(L){
 const N=5*L*L,site=(x,y,a)=>5*((((x%L)+L)%L)*L+((y%L)+L)%L)+a,edges=[],hub=[],edgeSites=[];
 for(let x=0;x<L;x++)for(let y=0;y<L;y++){hub.push(site(x,y,0),site(x,y,1));for(let e=0;e<3;e++){let dx=e===1?-1:0,dy=e===2?-1:0,E=site(x,y,e+2),A=site(x,y,0),B=site(x+dx,y+dy,1);edges.push([A,E],[B,E]);edgeSites.push({E,A,B})}}
 let A=hub.filter(x=>x%5===0),B=hub.filter(x=>x%5===1),adj=Array.from({length:N},()=>[]);for(let[u,v]of edges){adj[u].push(v);adj[v].push(u)}let seen=new Set([0]),q=[0];for(let i=0;i<q.length;i++)for(let j of adj[q[i]])if(!seen.has(j)){seen.add(j);q.push(j)}
 if(seen.size!==N||new Set(edges.map(a=>a.slice().sort((a,b)=>a-b).join(","))).size!==6*L*L||hub.some(i=>adj[i].length!==3)||edgeSites.some(e=>adj[e.E].length!==2)||A.length!==L*L||B.length!==L*L)throw Error("graph");
 return{L,N,edges,A,B,edgeSites,adj};
}
function echOpen(q,depth){
 const N=20,sc=10n**12n,ce=(a,b)=>a>=0n?(a+b-1n)/b:-((-a)/b),pop=x=>{let z=0;for(;x;x&=x-1)z++;return z};
 const map=(i,L)=>{let a=i%5,v=(i-a)/5,y=v%L,x=(v-y)/L;return [Math.floor(x/2)*(L/2)+Math.floor(y/2),5*((x%2)*2+y%2)+a]};
 const words=[],ix=new Int32Array(1<<20).fill(-1);for(let m=0;m<1<<20;m++)if(pop(m)===8){ix[m]=words.length;words.push(m)}
 if(q.length!==words.length||q.some(x=>!Number.isSafeInteger(x)||x<=0))throw Error("q");
 let Q=q.map(BigInt),g=makeGraph(4),local=g.edges.filter(([i,j])=>map(i,4)[0]===0&&map(j,4)[0]===0).map(([i,j])=>[map(i,4)[1],map(j,4)[1]]);
 if(local.length!==20)throw Error("local");
 let norm=0n,z=Array(20).fill(0n),Es=Array(local.length).fill(0n);
 for(let k=0;k<words.length;k++){let m=words[k],v=Q[k],p=v*v;norm+=p;for(let j=0;j<20;j++)z[j]+=m>>j&1?-p:p;for(let i=0;i<local.length;i++){let[a,b]=local[i];Es[i]+=((m>>a)^(m>>b))&1?-p-2n*v*Q[ix[m^(1<<a)^(1<<b)]]:p}}
 let rows=[];for(let L of [4,6,8]){let G=makeGraph(L),energy=0n,int=0,out=0,counts=Array(local.length).fill(0);for(let[a,b]of G.edges){let[u,i]=map(a,L),[v,j]=map(b,L);if(u===v){let k=local.findIndex(([x,y])=>x===i&&y===j||x===j&&y===i);if(k<0)throw Error("local edge");counts[k]++;int++;energy+=norm*Es[k]}else{out++;energy+=z[i]*z[j]}}
 let nt=L*L/4;if(int!==20*nt||out!==4*nt||counts.some(c=>c!==nt))throw Error("tile count");let den=4n*BigInt(G.N)*norm*norm;rows.push({L,N:G.N,int,out,energy:String(energy),den:String(den),siteUpper:String(ce(energy*sc,den)),rawTotalUpper:String(ce(energy*sc,norm*norm))})}
 let classTypes=[[3],[2],[3,2],[3,2,3],[2,3,2]];if(JSON.stringify(depth.map(c=>c.types))!==JSON.stringify(classTypes))throw Error("class types");let depths=[];for(let c of depth){let n=c.types.length,ds=c.ds,sp=c.edges,q=c.q.map(BigInt),words=Array.from({length:1<<(2*n)},(_,i)=>i).filter(m=>pop(m)===n),ix=new Map(words.map((m,i)=>[m,i]));if(q.length!==words.length||q.some(x=>x<=0n))throw Error("depth q"); let inner=Array.from({length:n-1},(_,i)=>[i,i+1]),expected=inner.flatMap(([a,b])=>[[a,b,1],[a+n,b+n,1]]); for(let i=0;i<n;i++){let d=c.types[i]-inner.filter(e=>e.includes(i)).length;if(d!==ds[i])throw Error("external degree");if(d)expected.push([i,i+n,-d])}if(JSON.stringify(expected)!==JSON.stringify(sp))throw Error("copy graph");let lo=null,hi=null;for(let i=0;i<words.length;i++){let m=words[i],v=q[i],H=0n;for(let[a,b,w]of sp){if(((m>>a)^(m>>b))&1)H+=-BigInt(w)*v-2n*BigInt(Math.abs(w))*q[ix.get(m^(1<<a)^(1<<b))];else H+=BigInt(w)*v}if(!lo||H*lo[1]<lo[0]*v)lo=[H,v];if(!hi||H*hi[1]>hi[0]*v)hi=[H,v]}if(lo.map(String).join()!==c.lo.join())throw Error("depth row");depths.push({types:c.types,states:words.length,lower:lo.map(String)})}
 // 3-producible floor -423/1000. Triple loss relative to singles <=3/8, exact pair loss=1/6.
 if(depth.length!==5||1000n*BigInt(depths[3].lower[0]) < -10952n*BigInt(depths[3].lower[1])||1000n*BigInt(depths[4].lower[0]) < -9952n*BigInt(depths[4].lower[1]))throw Error("class floor");
 // .0225 conservative entropy sufficient using ln2<.693148
 for(let r of rows){r.depthClassFloor="-423/1000";r.depthAtT="9/400";if(BigInt(r.siteUpper)*400n+423000000000n*400n+9n*693148000000n>=0n)throw Error("thermal margin")}
 let d=3n**41n*41n*8n,lnUpper=0n; // use common product denominator for odd terms and tail
 let A=0n,B=1n;for(let j=0;j<20;j++){let b=BigInt(2*j+1)*3n**BigInt(2*j+1);A=A*b+2n*B;B*=b} let tailD=4n*41n*3n**40n; // 2/(41*3^41)*(9/8)=3/(4*41*3^40), use 3 numerator
 A=A*tailD+3n*B;B*=tailD;if(A*1000000n>=693148n*B)throw Error("ln2 upper");
 let oldU="-466557670852";if(BigInt(oldU)*2500n+423000000000n*2500n+157n*693148000000n>=0n)throw Error("N20 thermal margin");
 return{norm:String(norm),local,z:z.map(String),Es:Es.map(String),rows,depths,N20:{sourceUpper:oldU,classFloor:"-423/1000",T:"157/2500"}};
}
if(typeof require==="function"&&typeof module==="object"&&require.main===module){let fs=require("fs");if(process.argv.length!==5)throw Error("usage node verify.js q.json depth.json expected.json");let [q,d,e]=process.argv.slice(2).map(f=>JSON.parse(fs.readFileSync(f,"utf8")));let r=echOpen(q,d);if(JSON.stringify(r)!==JSON.stringify(e))throw Error("rows mismatch");console.log(JSON.stringify({pass:true,states:q.length,rows:r.rows,N20:r.N20}));}
if(typeof module==="object")module.exports={echOpen};