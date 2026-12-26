function alternatePatch(rows,dual){
 const pc=x=>x.toString(2).replaceAll("0","").length, g=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a},f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("den");if(b<0n){a=-a;b=-b}let z=g(a,b);return[a/z,b/z]},p=s=>f(...s.split("/")),plus=(a,b)=>f(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),times=(a,b)=>f(a[0]*b[0],a[1]*b[1]),minus=(a,b)=>plus(a,[-b[0],b[1]]),z=f(0),one=f(1),ss=a=>a.join("/");let out=[],planes=[];
 const edges=[[0,1],[0,3],[1,2],[1,4],[2,5],[3,4],[4,5]];
 for(let rr of rows){if(JSON.stringify(rr.E)!==JSON.stringify(edges))throw Error("geometry");if(rr.states.length!==225||rr.q.length!==225||new Set(rr.states).size!==225)throw Error("state count");
 let Q=new Map(rr.states.map((s,i)=>[s,BigInt(rr.q[i])])),norm=0n,D=0n,K=edges.map(()=>0n),hops=0;
 for(let [s,v]of Q){if(pc(s&63)!==2||pc(s>>6)!==2)throw Error("rank");norm+=v*v;D+=BigInt(pc((s&63)&(s>>6)))*v*v;
 for(let [j,[a,b]]of edges.entries())for(let spin=0;spin<2;spin++){let i=a+6*spin,k=b+6*spin;if(((s>>i)&1)===((s>>k)&1))continue;let target=s^(1<<i)^(1<<k),mask=((1<<Math.max(i,k))-1)^((1<<(Math.min(i,k)+1))-1),sg=pc(s&mask)%2?-1n:1n;if(!Q.has(target))throw Error("target");K[j]-=v*Q.get(target)*sg;hops++;}}
 if(norm.toString()!==rr.Norm||D.toString()!==rr.D||K.some((x,i)=>String(x)!==rr.K[i]))throw Error("matrix");
 let c=minus(f(2n*D,3n*norm),f(3,2)),slopes=[plus(f(K[0]+K[2]+K[5]+K[6],24n*norm),f(1,8)),plus(f(K[1]+K[4],12n*norm),f(1,8)),plus(f(K[3],6n*norm),f(1,8))];planes.push({c,slopes});
 out.push({norm:String(norm),D:String(D),K:K.map(String),hops,c:ss(c),slopes:slopes.map(ss)});
 }
 let w=dual.w.map(p),idx=dual.idx,ws=w.reduce(plus,z);if(w.some(a=>a[0]<=0n)||ss(ws)!=="1/1")throw Error("weights");let combined=[0,1,2].map(j=>idx.reduce((sum,i,k)=>plus(sum,times(w[k],planes[i].slopes[j])),z));let ceiling=idx.reduce((sum,i,k)=>plus(sum,times(w[k],planes[i].c)),z);if(combined.some(x=>x[0]!==0n)||ss(ceiling)!==dual.ceiling)throw Error("dual");
 // Generate all literal nearest periodic physical edges independently, and cover using all placements.
 let cov=new Map,siteCount=Array(36).fill(0);for(let a=0;a<36;a++)for(let b=a+1;b<36;b++){let dx=Math.abs(a%6-b%6),dy=Math.abs((a/6|0)-(b/6|0));dx=Math.min(dx,6-dx);dy=Math.min(dy,6-dy);if(dx+dy===1)cov.set(a+","+b,Array(7).fill(0));}
 for(let anchor=0;anchor<36;anchor++)for(let swap=0;swap<2;swap++){let sites=Array.from({length:6},(_,i)=>{let x=i%3,y=i/3|0;return ((anchor/6|0)+(swap?x:y))%6*6+(anchor%6+(swap?y:x))%6;});if(new Set(sites).size!==6)throw Error("injective");for(let s of sites)siteCount[s]++;for(let [j,[a,b]]of edges.entries()){let key=[sites[a],sites[b]].sort((a,b)=>a-b).join(",");if(!cov.has(key))throw Error("physical");cov.get(key)[j]++;}}
 if(cov.size!==72||siteCount.some(x=>x!==12)||[...cov.values()].some(x=>x.some(y=>y!==1)))throw Error("cover");
 // use explicit cosine integer values as independent multiplicity count instead of sorting for energy
 let oneDim=new Map([[2,1],[1,2],[-1,2],[-2,1]]),deg=new Map;for(let [u,n]of oneDim)for(let [v,m]of oneDim)deg.set(-u-v,(deg.get(-u-v)||0)+n*m);let remaining=12,energy=0;for(let [x,n]of [...deg].sort((a,b)=>a[0]-b[0])){let k=Math.min(n,remaining);energy+=k*x;remaining-=k}if(energy*2!==-54)throw Error("kinetic");
 return {out,idx,w:w.map(ss),combined:combined.map(ss),ceiling:ss(ceiling),cover:{sites:36,perSite:12,edges:72,eachLabel:1},freeTotal:energy*2,freePerSpinSpectrum:[...deg].sort((a,b)=>a[0]-b[0])};
}