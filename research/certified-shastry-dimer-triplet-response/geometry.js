function geometry(){
const assert=(x,m)=>{if(!x)throw Error(m)};let out=[];
for(let L of [4,6,8,12,16]){let mod=x=>(x%L+L)%L,site=(x,y)=>mod(x)*L+mod(y),dims=[],owners=Array(L*L).fill(null),patch=new Map,edges=new Set,NN=new Set,links=[],direct=new Set;
for(let x=0;x<L;x++)for(let y=0;y<L;y++)if((x+y)%2===0){let d=x%2===0?[site(x,y),site(x+1,y+1)]:[site(x+1,y),site(x,y+1)],o=x%2===0?[site(x+1,y),site(x,y+1)]:[site(x,y),site(x+1,y+1)],k=dims.length;for(let[i,s]of d.entries()){assert(owners[s]===null,"dimer matching");owners[s]=[k,i]}dims.push({x,y,d,o});patch.set(x+","+y,k)}
assert(owners.every(x=>x!==null)&&dims.length===L*L/2,"all dimers");let ek=(i,j)=>Math.min(i,j)+","+Math.max(i,j);
for(let x=0;x<L;x++)for(let y=0;y<L;y++){let i=site(x,y);NN.add(ek(i,site(x+1,y)));NN.add(ek(i,site(x,y+1)))}
for(let [i,q]of dims.entries())for(let a of q.o){let [j,which]=owners[a];assert(i!==j&&!direct.has(ek(i,j)),"link unique");direct.add(ek(i,j));links.push({i,j,which});for(let s of q.d){assert(NN.has(ek(s,a))&&!edges.has(ek(s,a)),"literal side");edges.add(ek(s,a))}}
assert(edges.size===NN.size&&NN.size===2*L*L&&links.length===L*L,"cover");let deg=Array(dims.length).fill(0),inDeg=deg.slice(),outDeg=deg.slice(),adj=deg.map(()=>new Set);for(let {i,j}of links){deg[i]++;deg[j]++;outDeg[i]++;inDeg[j]++;adj[i].add(j);adj[j].add(i)}
assert(deg.every(x=>x===4)&&inDeg.every(x=>x===2)&&outDeg.every(x=>x===2),"oriented regular");let parity=dims.map(q=>q.x%2);assert(links.every(e=>parity[e.i]!==parity[e.j]),"effective bipartite");for(let color of [0,1]){let start=parity.indexOf(color),seen=new Set([start]),q=[start];for(let p=0;p<q.length;p++)for(let j of adj[q[p]])for(let k of adj[j])if(!seen.has(k)){seen.add(k);q.push(k)}assert(seen.size===dims.length/2&&[...seen].every(k=>parity[k]===color),"same sublattice connectivity");}
let maxOn=0,maxHop=0;for(let e of links){const incident=S=>links.filter(f=>S.includes(f.i)||S.includes(f.j));let s=[e.i,e.j],on=incident(s).length,h=0;for(let f of incident(s)){let S=[...new Set([...s,f.i,f.j])];h+=incident(S).length}maxOn=Math.max(maxOn,on);maxHop=Math.max(maxHop,h)}assert(maxOn===7&&maxHop===67,"nested counts");
out.push({L,N:L*L,dimers:dims.length,physical_sides:NN.size,links:links.length,in_out:2,degree:4,max_on:maxOn,max_hop:maxHop})}
return out
}
if(typeof require!=="undefined"&&require.main===module)console.log(JSON.stringify(geometry(),null,2))
