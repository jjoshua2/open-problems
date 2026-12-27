
function tree6Setup(){
 let n=19,edges=[[0,6,0],[0,7,0],[0,8,1],[1,6,2],[1,9,2],[2,7,2],[2,10,2],[1,11,3],[2,12,3],[3,8,4],[3,13,5],[3,14,5],[4,9,6],[5,10,6],[4,15,7],[4,16,7],[5,17,7],[5,18,7]],gens=[],pairs=[[1,2],[4,5],[6,7],[9,10],[11,12],[15,17],[16,18]],p=Array.from({length:n},(_,i)=>i);for(let[a,b]of pairs)[p[a],p[b]]=[p[b],p[a]];gens.push(p);for(let[a,b]of [[13,14],[15,16],[17,18]]){let p=Array.from({length:n},(_,i)=>i);[p[a],p[b]]=[p[b],p[a]];gens.push(p)}
 let pop=x=>{let z=0;for(;x;x&=x-1)z++;return z},words=[],ix=new Int32Array(1<<n).fill(-1),reps=[],mult=[];for(let m=0;m<1<<n;m++)if(pop(m)===9){words.push(m);if(ix[m]>=0)continue;let i=reps.length,Q=[m];ix[m]=i;for(let j=0;j<Q.length;j++)for(let p of gens){let x=0;for(let k=0;k<n;k++)if(Q[j]>>k&1)x|=1<<p[k];if(ix[x]<0){ix[x]=i;Q.push(x)}else if(ix[x]!==i)throw Error("orbit")}reps.push(m);mult.push(Q.length)}
 let rows=reps.map(m=>{let d=Array(8).fill(0),off=[];for(let[a,b,t]of edges){let opp=((m>>a)^(m>>b))&1;d[t]+=opp?-1:1;if(opp)off.push([ix[m^(1<<a)^(1<<b)],t])}return{d,off}});return{n,edges,gens,reps,mult,rows,words,ix,count:[2,1,4,2,1,2,2,4]}
}
function run6(g,w,it=160,seed){
 let n=g.reps.length,v=seed?Float64Array.from(seed):new Float64Array(n).fill(1),z=new Float64Array(n),diag=g.rows.map(r=>r.d.reduce((t,x,i)=>t+x*w[i],0)),off=g.rows.map(r=>r.off.map(([k,t])=>[k,2*w[t]])),shift=g.edges.reduce((s,e)=>s+w[e[2]],0);
 for(let j=0;j<it;j++){let mx=0;for(let i=0;i<n;i++){let a=(shift-diag[i])*v[i];for(let[k,u]of off[i])a+=u*v[k];z[i]=a;mx=Math.max(mx,a)}for(let i=0;i<n;i++)z[i]/=mx;[v,z]=[z,v]}
 let norm=0,E=0,grad=Array(w.length).fill(0),lo=Infinity;for(let i=0;i<n;i++){let p=v[i]*g.mult[i];norm+=p*v[i];let h=diag[i]*v[i],d=g.rows[i].d;for(let t=0;t<d.length;t++)grad[t]+=p*v[i]*d[t];for(let[k,t]of g.rows[i].off){grad[t]-=2*p*v[k];h-=2*w[t]*v[k]}lo=Math.min(lo,h/v[i])}
 let site=grad.reduce((s,x,t)=>s+x*w[t],0)/norm/60;return{w:w.slice(),site,lo:lo/60,grad:grad.map((x,t)=>x/norm/g.count[t]),v:Array.from(v)}
}
function norm6(g,w){let z=w.reduce((s,x,i)=>s+x*g.count[i],0);return w.map(x=>18*x/z)}
function screen6(){let g=tree6Setup(),rows=[],best=null,tryW=(w,it,seed,name)=>{let r=run6(g,norm6(g,w),it,seed);rows.push({name,w:r.w,site:r.site,lo:r.lo,grad:r.grad});if(!best||r.site>best.site)best=r;notify(rows[rows.length-1]);return r};tryW(Array(8).fill(1),240,null,"uniform");tryW([1758,1758,1393,983,939,539,885,519],240,null,"transferred");let cur=best,step=.25;
 for(let i=0;i<10;i++){let mean=cur.grad.reduce((s,x,i)=>s+x*g.count[i],0)/18,w=cur.w.map((x,j)=>Math.max(.08,x+step*(cur.grad[j]-mean))),r=tryW(w,160,cur.v,"gradient"+i);if(r.site>=cur.site-1e-10){cur=r;step=Math.min(.5,step*1.12)}else step*=.5}
 let refined=tryW(best.w,500,best.v,"refined");return {rows,dim:g.words.length,orbits:g.reps.length,best:{w:refined.w,site:refined.site,lo:refined.lo,v:refined.v},edges:g.edges,count:g.count,gens:g.gens}
}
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
}
function cover6(g,shape,w){let hubs=[...g.A,...g.B],nbr=new Map(hubs.map(h=>[h,[]]));for(let s of g.edgeSites){nbr.get(s.A).push([s.B,s.E]);nbr.get(s.B).push([s.A,s.E])}let edge=(a,b)=>nbr.get(a).find(e=>e[0]===b)?.[1],key=(a,b)=>[Math.min(a,b),Math.max(a,b)].join(),counts=new Map(g.edges.map(([a,b])=>[key(a,b),Array(w.length).fill(0)])),copies=0;
 for(let a of hubs){let near=nbr.get(a).map(x=>x[0]).sort((a,b)=>a-b);for(let c of near){let [b,d]=near.filter(x=>x!==c);for(let e of nbr.get(b).filter(x=>x[0]!==a).map(x=>x[0]))for(let f of nbr.get(d).filter(x=>x[0]!==a).map(x=>x[0])){let va=[a,b,d,c,e,f,edge(a,b),edge(a,d),edge(a,c),edge(b,e),edge(d,f)];va.push(...nbr.get(b).filter(x=>x[0]!==a&&x[0]!==e).map(x=>x[1]),...nbr.get(d).filter(x=>x[0]!==a&&x[0]!==f).map(x=>x[1]),...nbr.get(c).filter(x=>x[0]!==a).map(x=>x[1]),...nbr.get(e).filter(x=>x[0]!==b).map(x=>x[1]),...nbr.get(f).filter(x=>x[0]!==d).map(x=>x[1]));if(va.length!==19||new Set(va).size!==19)throw Error("tree6 alias");for(let[i,j,t]of shape.edges){let c=counts.get(key(va[i],va[j]));if(!c)throw Error("edge");c[t]++}copies++}}}
 let incidence=shape.count.map(x=>4*x),multiplicity=incidence.reduce((s,x,i)=>s+x*w[i],0);if(copies!==24*g.L*g.L||multiplicity!==72000)throw Error("normalization");for(let a of counts.values())if(a.join()!==incidence.join()||a.reduce((s,x,i)=>s+x*w[i],0)!==multiplicity)throw Error("coverage");return{L:g.L,N:g.N,copies,physical:counts.size,incidence,multiplicity,divisor:60000}
}
function exact6(P){let g=tree6Setup(),w=P.best.w.map(x=>Math.round(x*1000)),sum=w.reduce((s,x,i)=>s+x*g.count[i],0);w[1]+=18000-sum;if(w.some(x=>x<=0)||w.reduce((s,x,i)=>s+x*g.count[i],0)!==18000)throw Error("weights");let v=run6(g,w.map(x=>x/1000),500,P.best.v),q=v.v.map(x=>Math.max(1,Math.round(x*1e12))),cert=weightedCert(g,w,q,60000),covers=[];for(let L of [2,4,6,8])try{covers.push(cover6(makeGraph(L),g,w))}catch(e){if(L!==2||e.message!=="tree6 alias")throw e;covers.push({L,rejected:e.message})}
 const oldN=-8946751059n,oldD=18788162500n,S=10n**12n;if(BigInt(cert.siteLower)*oldD<oldN*S+oldD*S/2000n)throw Error("material gate");return{w,cert,covers,shape:{n:g.n,edges:g.edges,gens:g.gens,reps:g.reps,mult:g.mult,count:g.count},q}
}
