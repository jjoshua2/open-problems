function weightedStarSetup(){
 let n=13,hub=4,edges=[];for(let i=1;i<=3;i++){edges.push([0,i+3,0],[i,i+3,1]);for(let j=0;j<2;j++)edges.push([i,7+2*(i-1)+j,2])}
 let gens=[];for(let [a,b]of [[1,2],[2,3]]){let p=Array.from({length:n},(_,i)=>i);for(let [x,y]of [[a,b],[a+3,b+3],[7+2*(a-1),7+2*(b-1)],[8+2*(a-1),8+2*(b-1)]])[p[x],p[y]]=[p[y],p[x]];gens.push(p)}for(let i=1;i<=3;i++){let p=Array.from({length:n},(_,i)=>i),a=7+2*(i-1);[p[a],p[a+1]]=[p[a+1],p[a]];gens.push(p)}
 let pop=x=>{let z=0;for(;x;x&=x-1)z++;return z},words=[],ix=new Int32Array(1<<n).fill(-1),reps=[],mult=[];for(let m=0;m<1<<n;m++)if(pop(m)===6){words.push(m);if(ix[m]>=0)continue;let i=reps.length,Q=[m];ix[m]=i;for(let j=0;j<Q.length;j++)for(let p of gens){let x=0;for(let k=0;k<n;k++)if(Q[j]>>k&1)x|=1<<p[k];if(ix[x]<0){ix[x]=i;Q.push(x)}else if(ix[x]!==i)throw Error("orbit")}reps.push(m);mult.push(Q.length)}
 let rows=reps.map(m=>{let d=[0,0,0],off=[];for(let[a,b,t]of edges){let opp=((m>>a)^(m>>b))&1;d[t]+=opp?-1:1;if(opp)off.push([ix[m^(1<<a)^(1<<b)],t])}return{d,off}});return{n,edges,gens,reps,mult,rows,words:Array.from(words),ix:Array.from(ix)};
}
function weightedStarRun(g,ws,iterations=500){
 let n=g.reps.length,v=new Float64Array(n).fill(1),z=new Float64Array(n),diag=g.rows.map(r=>r.d.reduce((t,x,i)=>t+x*ws[i],0)),off=g.rows.map(r=>r.off.map(([k,t])=>[k,2*ws[t]])),shift=g.edges.reduce((s,e)=>s+ws[e[2]],0);
 for(let it=0;it<iterations;it++){let m=0;for(let i=0;i<n;i++){let a=(shift-diag[i])*v[i];for(let[k,w]of off[i])a+=w*v[k];z[i]=a;m=Math.max(m,a)}for(let i=0;i<n;i++)z[i]/=m;[v,z]=[z,v]}
 let norm=0,E=0;for(let i=0;i<n;i++){norm+=g.mult[i]*v[i]*v[i];let h=diag[i]*v[i];for(let[k,w]of off[i])h-=w*v[k];E+=g.mult[i]*h*v[i]}return{weights:ws,site:E/norm/40,proposal:Array.from(v,x=>Math.max(1,Math.round(x*1e12)))};
}
function tree5Setup(){
 let n=16,edges=[[0,5,0],[0,6,0],[0,7,0],[1,5,1],[1,8,1],[1,9,2],[2,6,3],[3,7,3],[2,10,4],[2,11,4],[3,12,4],[3,13,4],[4,8,5],[4,14,6],[4,15,6]],gens=[];
 let pairs=[[2,3],[6,7],[10,12],[11,13]],p=Array.from({length:n},(_,i)=>i);for(let[a,b]of pairs)[p[a],p[b]]=[p[b],p[a]];gens.push(p);for(let[a,b]of [[10,11],[12,13],[14,15]]){let p=Array.from({length:n},(_,i)=>i);[p[a],p[b]]=[p[b],p[a]];gens.push(p)}
 let pop=x=>{let z=0;for(;x;x&=x-1)z++;return z},words=[],ix=new Int32Array(1<<n).fill(-1),reps=[],mult=[];for(let m=0;m<1<<n;m++)if(pop(m)===8){words.push(m);if(ix[m]>=0)continue;let i=reps.length,Q=[m];ix[m]=i;for(let j=0;j<Q.length;j++)for(let p of gens){let x=0;for(let k=0;k<n;k++)if(Q[j]>>k&1)x|=1<<p[k];if(ix[x]<0){ix[x]=i;Q.push(x)}else if(ix[x]!==i)throw Error("orbit")}reps.push(m);mult.push(Q.length)}
 let rows=reps.map(m=>{let d=Array(7).fill(0),off=[];for(let[a,b,t]of edges){let opp=((m>>a)^(m>>b))&1;d[t]+=opp?-1:1;if(opp)off.push([ix[m^(1<<a)^(1<<b)],t])}return{d,off}});return{n,edges,gens,reps,mult,rows,words,ix:Array.from(ix),count:[3,2,1,2,4,1,2]}
}
function treeRun(g,ws,it=100,seed){
 let n=g.reps.length,v=seed?Float64Array.from(seed):new Float64Array(n).fill(1),z=new Float64Array(n),diag=g.rows.map(r=>r.d.reduce((t,x,i)=>t+x*ws[i],0)),off=g.rows.map(r=>r.off.map(([k,t])=>[k,2*ws[t]])),shift=g.edges.reduce((s,e)=>s+ws[e[2]],0);
 for(let j=0;j<it;j++){let m=0;for(let i=0;i<n;i++){let a=(shift-diag[i])*v[i];for(let[k,w]of off[i])a+=w*v[k];z[i]=a;m=Math.max(m,a)}for(let i=0;i<n;i++)z[i]/=m;[v,z]=[z,v]}
 let norm=0,E=0,grad=Array(ws.length).fill(0);for(let i=0;i<n;i++){let p=v[i]*g.mult[i];norm+=p*v[i];let d=g.rows[i].d;for(let t=0;t<d.length;t++)grad[t]+=p*v[i]*d[t];for(let[k,t]of g.rows[i].off)grad[t]-=2*p*v[k]}return{weights:ws,site:grad.reduce((s,x,t)=>s+x*ws[t],0)/norm/50,grad:grad.map((x,t)=>x/norm/g.count[t]),v:Array.from(v),proposal:Array.from(v,x=>Math.max(1,Math.round(x*1e12)))};
}