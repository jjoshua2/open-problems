function makeGraph(L){
 const N=5*L*L,site=(x,y,a)=>5*((((x%L)+L)%L)*L+((y%L)+L)%L)+a,edges=[],hub=[],edgeSites=[];
 for(let x=0;x<L;x++)for(let y=0;y<L;y++){hub.push(site(x,y,0),site(x,y,1));for(let e=0;e<3;e++){let dx=e===1?-1:0,dy=e===2?-1:0,E=site(x,y,e+2),A=site(x,y,0),B=site(x+dx,y+dy,1);edges.push([A,E],[B,E]);edgeSites.push({E,A,B})}}
 let A=hub.filter(x=>x%5===0),B=hub.filter(x=>x%5===1),adj=Array.from({length:N},()=>[]);for(let[u,v]of edges){adj[u].push(v);adj[v].push(u)}let seen=new Set([0]),q=[0];for(let i=0;i<q.length;i++)for(let j of adj[q[i]])if(!seen.has(j)){seen.add(j);q.push(j)}
 if(seen.size!==N||new Set(edges.map(a=>a.slice().sort((a,b)=>a-b).join(","))).size!==6*L*L||hub.some(i=>adj[i].length!==3)||edgeSites.some(e=>adj[e.E].length!==2)||A.length!==L*L||B.length!==L*L)throw Error("graph");
 return{L,N,edges,A,B,edgeSites,adj};
}
function weightedCert(g,w,q,divisor){
 let n=g.n,S=10n**12n,ix=new Int32Array(1<<n).fill(-1),pop=x=>{let z=0;for(;x;x&=x-1)z++;return z},Q=q.map(BigInt);if(Q.length!==g.reps.length||Q.some(x=>x<=0n)||w.some(x=>!Number.isSafeInteger(x)||x<=0))throw Error("q");
 let keys=new Set(g.edges.map(([a,b,t])=>[Math.min(a,b),Math.max(a,b),t].join()));for(let p of g.gens){if(p.length!==n||new Set(p).size!==n||p.some(x=>x<0||x>=n))throw Error("perm");for(let[a,b,t]of g.edges)if(!keys.has([Math.min(p[a],p[b]),Math.max(p[a],p[b]),t].join()))throw Error("automorphism")}
 for(let i=0;i<g.reps.length;i++){let m=g.reps[i],O=[m];if(ix[m]>=0||pop(m)!==Math.floor(n/2))throw Error("rep");ix[m]=i;for(let j=0;j<O.length;j++)for(let p of g.gens){let x=0;for(let k=0;k<n;k++)if(O[j]>>k&1)x|=1<<p[k];if(ix[x]<0){ix[x]=i;O.push(x)}else if(ix[x]!==i)throw Error("overlap")}if(Math.min(...O)!==m||O.length!==g.mult[i])throw Error("orbit")}
 let lo=null,hi=null,Norm=0n,E=0n,b=0,lmask=0;for(let m=0;m<1<<n;m++)if(pop(m)===Math.floor(n/2)){let v=Q[ix[m]],h=0n;if(v===undefined)throw Error("missing");for(let[a,c,t]of g.edges){let d=BigInt(w[t]);if(((m>>a)^(m>>c))&1)h-=d*(v+2n*Q[ix[m^(1<<a)^(1<<c)]]);else h+=d*v}if(!lo||h*lo[1]<lo[0]*v){lo=[h,v];lmask=m}if(!hi||h*hi[1]>hi[0]*v)hi=[h,v];Norm+=v*v;E+=v*h;b++}
 let f=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-f(-a,b);return{states:b,orbits:Q.length,rawRatio:lo.map(String),rawMax:hi.map(String),loWord:lmask,norm:String(Norm),energy:String(E),siteLower:String(f(lo[0]*S,lo[1]*BigInt(divisor))),siteRayUpper:String(ce(E*S,Norm*BigInt(divisor))),divisor};
}function weightedCover(g,kind,weights){
 let hubs=[...g.A,...g.B],nbr=new Map(hubs.map(h=>[h,[]]));for(let s of g.edgeSites){nbr.get(s.A).push([s.B,s.E]);nbr.get(s.B).push([s.A,s.E])}let edge=(a,b)=>nbr.get(a).find(e=>e[0]===b)?.[1],key=(a,b)=>[Math.min(a,b),Math.max(a,b)].join(),counts=new Map(g.edges.map(([a,b])=>[key(a,b),Array(weights.length).fill(0)])),H=kind===4?[[0,4,0],[1,4,1],[1,7,2],[1,8,2],[0,5,0],[2,5,1],[2,9,2],[2,10,2],[0,6,0],[3,6,1],[3,11,2],[3,12,2]]:[[0,5,0],[0,6,0],[0,7,0],[1,5,1],[1,8,1],[1,9,2],[2,6,3],[3,7,3],[2,10,4],[2,11,4],[3,12,4],[3,13,4],[4,8,5],[4,14,6],[4,15,6]],copies=0;
 for(let a of hubs){let near=nbr.get(a).map(x=>x[0]).sort((i,j)=>i-j);if(kind===4){let va=[a,...near,...near.map(b=>edge(a,b))];for(let b of near)va.push(...nbr.get(b).filter(e=>e[0]!==a).map(e=>e[1]));if(new Set(va).size!==13)throw Error("star alias");for(let[i,j,t]of H){let c=counts.get(key(va[i],va[j]));if(!c)throw Error("edge");c[t]++}copies++}else{for(let b of near){let [c,d]=near.filter(x=>x!==b);for(let e of nbr.get(b).filter(x=>x[0]!==a).map(x=>x[0])){let va=[a,b,c,d,e,edge(a,b),edge(a,c),edge(a,d),edge(b,e)];va.push(...nbr.get(b).filter(x=>x[0]!==a&&x[0]!==e).map(x=>x[1]),...nbr.get(c).filter(x=>x[0]!==a).map(x=>x[1]),...nbr.get(d).filter(x=>x[0]!==a).map(x=>x[1]),...nbr.get(e).filter(x=>x[0]!==b).map(x=>x[1]));if(new Set(va).size!==16)throw Error("tree alias");for(let[i,j,t]of H){let c=counts.get(key(va[i],va[j]));if(!c)throw Error("edge");c[t]++}copies++}}}}
 let incidence=kind===4?[1,1,2]:[6,4,2,4,8,2,4],multiplicity=incidence.reduce((s,x,i)=>s+x*weights[i],0);for(let a of counts.values())if(a.join()!==incidence.join()||a.reduce((s,x,i)=>s+x*weights[i],0)!==multiplicity)throw Error("coverage");if(copies!==(kind===4?2:12)*g.L*g.L||multiplicity!==(kind===4?4000:30000))throw Error("normalization");return{L:g.L,N:g.N,kind,copies,physical:counts.size,incidence,multiplicity};
}
function verifyWeighted(input,expected){
 let {g4,g5,w4,w5,q4,q5,q5uniform}=input;
 let E4=[];for(let i=1;i<=3;i++)E4.push([0,i+3,0],[i,i+3,1],[i,7+2*(i-1),2],[i,8+2*(i-1),2]);
 let E5=[[0,5,0],[0,6,0],[0,7,0],[1,5,1],[1,8,1],[1,9,2],[2,6,3],[3,7,3],[2,10,4],[2,11,4],[3,12,4],[3,13,4],[4,8,5],[4,14,6],[4,15,6]];
 if(JSON.stringify(E4)!==JSON.stringify(g4.edges)||JSON.stringify(E5)!==JSON.stringify(g5.edges)||g4.n!==13||g5.n!==16||w4.reduce((s,x,i)=>s+x*[1,1,2][i],0)!==4000||w5.reduce((s,x,i)=>s+x*[3,2,1,2,4,1,2][i],0)!==15000)throw Error("shape");
 let exact=[weightedCert(g4,w4,q4,40000),weightedCert(g5,w5,q5,50000)],uniform=weightedCert(g5,Array(7).fill(1000),q5uniform,50000);
 if(JSON.stringify(exact)!==JSON.stringify(expected.exact)||JSON.stringify(uniform)!==JSON.stringify(expected.uniform))throw Error("local replay");
 let covers=[];for(let L of [2,4,6,8])for(let k of [4,5]){try{covers.push(weightedCover(makeGraph(L),k,k===4?w4:w5))}catch(e){if(L!==2||k!==5||e.message!=="tree alias")throw e;covers.push({L,kind:k,fail:e.message})}}
 if(JSON.stringify(covers)!==JSON.stringify(expected.covers))throw Error("cover replay");
 let oldN=-129620970019n,oldD=267379407800n,scale=10n**12n;
 for(let r of exact){if(BigInt(r.siteLower)*oldD<=oldN*scale+oldD*scale/1000n)throw Error("material");}
 let controls=[];for(let t of [0,1]){let g=JSON.parse(JSON.stringify(g4)),v=q4.slice();if(t===0)v[0]=0;else g.gens[0][0]=1;try{weightedCert(g,w4,v,40000);throw Error("accepted")}catch(e){if(e.message==="accepted")throw e;controls.push(e.message)}}
 return{patches:3,localRows:exact.reduce((s,r)=>s+r.states,0)+uniform.states,actualGeometries:3,covers:covers.filter(x=>!x.fail).length,aliasControls:covers.filter(x=>x.fail).length,rejected:controls,selected:exact[1].siteLower};
}
if(typeof require==="function"&&typeof module==="object"&&require.main===module){if(process.argv.length!==4)throw Error("usage node verify.js input.json expected.json");let fs=require("fs");console.log(JSON.stringify(verifyWeighted(...process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,"utf8"))))));}
if(typeof module==="object")module.exports={verifyWeighted};